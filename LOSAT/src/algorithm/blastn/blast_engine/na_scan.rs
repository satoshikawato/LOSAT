//! The scan of a blastn subject chunk with a lookup table that is not two-stage (the direct
//! table `PvDirectLookup`, or the na table `NaLookupTable`), whose lookup width is the word size
//! (word sizes 4 to 8, `coordination.rs` `choose_na_lookup_table`), as
//! `prelim_subject::prelim_chunk_hits` runs it when LOSAT_X_PAIRPARNA (`x_pair_seed_na.rs`) does
//! not take the chunk, on the chunk's thread (`scan_na_lookup`): the subject's words in scan order
//! (`scan_subject_kmers_with_ranges`), and for each lookup hit of a word, in the table's order,
//! its diagonal and the `last_hit` test, in two-hit mode the off-diagonal search of a single word
//! (`pair_extend::off_diagonal_found`, which the steps of the offset pairs of a two-stage table
//! call too), the bound of a seed that cannot reach the cutoff (LOSAT_X_BNSEEDBOUND,
//! `x_ungap_count::SeedBound`), first under thresholds that hold for every context, on the
//! subject's letters beside the word, which are unpacked once a word (LOSAT_X_BNFLANKS), then, for
//! a seed that is left, its context, the bound under the context's own thresholds, the ungapped
//! extension, the cutoff test and the save of the initial hit. A seed goes through these steps as
//! the scan finds it (no batch of offset pairs) and has no word extension (the word is the lookup
//! word). On a worker's one-hit diagonal hash, which is searched without the history of the
//! one-thread table (`diag_spec.rs`), the table keeps, per bucket, what the check in ordinal order
//! needs to know of the hits' decisions and inserts.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684 (the loop of
//! `BlastNaWordFinder`, :1597-1695), where `scansub` is a scanner of
//! c++/src/algo/blast/core/blast_nascan.c and `extend` is `s_BlastNaExtendDirect` (:963-1030),
//! which `BlastChooseNaExtend` picks when the lookup width is the word length (:1811-1812 for the
//! small table, :1828-1829 for the na table)
//!
//! This module is a child of `run` for the items it keeps private (the types `DiagHashTable`,
//! `SubjectChunk` and `UngappedHit`; `scan_subject_kmers_with_ranges`, `select_mb_scan_kind`,
//! `x_push_ungapped`, `mask_lookup_index` and `packed_kmer_at_seed_mask`). The fold of
//! LOSAT_X_PAIRPARNA (`x_pair_seed_na.rs` `fold_na_t`) does the steps of one-hit mode with the
//! diagonal hash in the same order (`x_pair_seed_na::context_left`: the bound's two functions,
//! `SeedBound::batch_rejects` and `SeedBound::context_rejects`, and the context between them).
//! What the scan reads is `NaScanInputs` (the batch's word finder, `prelim_subject::ScanBatch` or
//! `special_subject`'s copy, and the chunk's own values), and what it writes is `NaScanState`, both
//! built once per chunk. Nothing here runs on the pool.

use super::pair_extend;
use super::prelim_subject::ScanBatch;
use super::query_batches::{of_batch, BatchHashes, BatchQuery, BatchSet};
use super::x_bnunits::{ScanHook, ScanPoint, Split};
use super::{
    blastn_trace, scan_subject_kmers_with_ranges, select_mb_scan_kind, x_push_ungapped,
    DiagHashTable, DiagStruct, SubjectChunk, UngappedHit,
};
use crate::algorithm::blastn::extension::UngappedData;
use crate::algorithm::blastn::x_ungap_count::{SeedBound, SeedFate, SeedReach};

/// What the scan of one subject chunk with a table that is not two-stage reads: the batch's word
/// finder (`ScanBatch` or `special_subject`'s copy: the tables, the word length `safe_k`,
/// the scan step, the query block, the cutoffs, the scoring, the diagonal table's form and sizes,
/// the window and the off-diagonal range, the level bound's constants, the diagnostics), and the
/// chunk's own values: the packed subject from the chunk's start, the chunk's length, ranges and
/// whether the subject is masked, the chunk (its offset in the subject), the diagonal table's
/// offset for this chunk, whether the hash's retrieve takes the level bound of LOSAT_X_DIAGLV, and
/// the subject's index and trace id. Built once per chunk by `prelim_chunk_hits`, after
/// LOSAT_X_PAIRPARNA declines the chunk, with the names there.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:964-969,985-992
/// (`s_BlastNaExtendDirect`) and :651,656,658 (`s_BlastnDiagTableExtendInitialHit`; the hash's
/// function has the same lines at :819,823,825)
/// The level bound and the diagnostics have no NCBI counterpart.
pub(super) struct NaScanInputs<'a> {
    pub(super) scan: &'a ScanBatch<'a>,
    pub(super) search_seq_packed: &'a [u8],
    pub(super) s_len: usize,
    pub(super) subject_seq_ranges: &'a [(i32, i32)],
    pub(super) subject_masked: bool,
    pub(super) chunk: &'a SubjectChunk,
    pub(super) diag_offset: isize,
    pub(super) x_lv_ref: bool,
    pub(super) s_idx: usize,
    pub(super) s_id: &'a str,
}

/// What the scan writes: the chunk's initial hits, the diagonal table (the array's levels and
/// lengths, or the hash), and the debug counters (the subject positions scanned, the lookup hits,
/// the seeds in the debug window, the hits under the cutoff and the hits saved). Built once per
/// chunk by `prelim_chunk_hits` with `NaScanInputs`, from its scratch and its counters
/// (references only, the types the scan had as a branch of that fn); its borrows end with
/// the call.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:970-971
/// (`s_BlastNaExtendDirect`), :641-642 (`s_BlastnDiagTableExtendInitialHit`) and :809
/// (`s_BlastnDiagHashExtendInitialHit`)
/// The counters and the time have no NCBI counterpart (diagnostics only).
pub(super) struct NaScanState<'s> {
    /// The chunk's initial hits (NCBI's `init_hitlist`).
    pub(super) ungapped_hits: &'s mut Vec<UngappedHit>,
    /// The diagonal array (a query block of at most 8000 letters) or the diagonal hash.
    pub(super) hit_level_array: &'s mut Vec<DiagStruct>,
    pub(super) hit_len_array: &'s mut Vec<u8>,
    pub(super) diag_hash: &'s mut DiagHashTable,
    /// The hashes of the NCBI batches after the first one (`query_batches.rs`).
    pub(super) more_hashes: &'s mut [DiagHashTable],
    pub(super) searched: BatchSet,
    /// The time of the ungapped extensions so far (LOSAT_TIMING; 0 at the start of a chunk), which
    /// the scan's time leaves out.
    pub(super) scan_pause_ns: u64,
    /// The debug counters (written only when `debug_enabled`).
    pub(super) dbg_total_s_positions: &'s mut usize,
    pub(super) dbg_seeds_found: &'s mut usize,
    pub(super) dbg_window_seeds: &'s mut usize,
    pub(super) dbg_ungapped_low: &'s mut usize,
    pub(super) dbg_gapped_attempted: &'s mut usize,
}

impl NaScanState<'_> {
    /// The diagonal hash of NCBI batch `batch` (0 with a table of one batch, `SEVERAL` false).
    #[inline(always)]
    fn hash<const SEVERAL: bool>(&mut self, batch: usize) -> &mut DiagHashTable {
        if SEVERAL {
            of_batch(&mut *self.diag_hash, &mut *self.more_hashes, batch)
        } else {
            &mut *self.diag_hash
        }
    }
}

/// EXPERIMENT (LOSAT_X_BNUNITS): `scan_na_lookup` of `prelim_subject::prelim_chunk_hits`: without
/// `split` the reference walk; with it (a chunk whose stage found no idle thread) the walk with the
/// split hook, its own instance. Returns where the scan stopped (`None`: the whole chunk).
#[inline(always)]
pub(super) fn scan_na_with(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    split: Option<Split<'_, '_>>,
) -> Option<ScanPoint> {
    match split {
        None => {
            scan_na_lookup(x, state, ());
            None
        }
        Some(hook) => scan_na_lookup(x, state, hook),
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
/// LOSAT_X_BNSEEDBOUND: whether the batch's bound of the seeds (`ScanBatch::seed_bound`; none:
/// `false`) proves that the exact extension of the seed at query offset `q_off` and chunk offset
/// `s_off` cannot reach `cutoff`, its context's cutoff, on flanks unpacked for this seed: the
/// question of a search with LOSAT_X_BNFLANKS off.
#[inline(never)]
fn seed_rejected<const SEVERAL: bool>(
    x: &NaScanInputs<'_>,
    q_off: usize,
    s_off: usize,
    context_idx: usize,
    cutoff: i32,
) -> bool {
    let scan = x.scan;
    scan.seed_bound.is_some_and(|bound| {
        BatchQuery::of::<SEVERAL>(
            scan.query_batches,
            scan.encoded_query_concat_blastna,
            context_idx,
        )
        .rejects(
            bound,
            x.search_seq_packed,
            q_off,
            s_off,
            x.s_len,
            scan.x_dropoff_scores[context_idx],
            cutoff,
        )
    })
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:740-749
/// The ungapped extension of the seed at query offset `q_off` (in the concatenated query) and
/// chunk offset `s_off`: the exact walk, with the seed's word from the bound of the seeds
/// (LOSAT_X_BNSEEDBOUND; without a word when it is off), or the approximate one. Inlined into its
/// one caller, `extend_hit`.
#[inline(always)]
fn extend_seed<const SEVERAL: bool>(
    x: &NaScanInputs<'_>,
    q_off: usize,
    s_off: usize,
    context_idx: usize,
) -> UngappedData {
    let scan = x.scan;
    let x_dropoff = scan.x_dropoff_scores[context_idx];
    let query = BatchQuery::of::<SEVERAL>(
        scan.query_batches,
        scan.encoded_query_concat_blastna,
        context_idx,
    );
    if scan.exact_ungapped {
        query.extend_counted_seed(
            x.search_seq_packed,
            q_off,
            s_off,
            x.s_len,
            x_dropoff,
            scan.score_matrix,
            scan.seed_bound,
        )
    } else {
        query.extend_approx(
            x.search_seq_packed,
            q_off,
            s_off,
            s_off + scan.safe_k,
            x.s_len,
            x_dropoff,
            scan.nucl_score_table,
            scan.reduced_cutoff_scores[context_idx],
            scan.score_matrix,
        )
    }
}

/// No NCBI counterpart (diagnostics): whether the seed at position `q_pos` of its context and
/// subject position `s_pos` is in the debug window.
fn in_debug_window(scan: &ScanBatch<'_>, q_pos: usize, s_pos: usize) -> bool {
    scan.debug_window
        .is_some_and(|(q_start, q_end, s_start, s_end)| {
            (q_start..=q_end).contains(&q_pos) && (s_start..=s_end).contains(&s_pos)
        })
}

/// No NCBI counterpart (diagnostics only): the counters and the trace line of the lookup hit at
/// query offset `q_off` and chunk offset `s_off`, on diagonal `diag`, one of the `hits` of the
/// subject word `kmer`.
#[cold]
#[inline(never)]
fn observe_seed(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    q_off: usize,
    s_off: usize,
    diag: isize,
    kmer: u64,
    hits: usize,
) {
    let (scan, safe_k) = (x.scan, x.scan.safe_k);
    let context_idx = scan.query_context_index.context_for_offset(q_off);
    let ctx = &scan.query_contexts[context_idx];
    let q_pos = q_off - ctx.query_offset as usize;
    let s_pos = s_off + x.chunk.offset;
    if scan.debug_enabled && in_debug_window(scan, q_pos, s_pos) {
        *state.dbg_window_seeds += 1;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
    if scan.blastn_trace_enabled
        && blastn_trace::should_trace_range(
            "seed",
            context_idx as u32,
            x.s_idx,
            x.s_id,
            q_pos as i32,
            q_pos.saturating_add(safe_k) as i32,
            s_pos,
            s_pos.saturating_add(safe_k),
            ctx.len,
            ctx.frame,
        )
    {
        blastn_trace::log(
            "seed",
            format!(
                "subject={}({}) context={} q_off={} s_off={} word_length={} lookup_index={} diag={} hits_for_lookup={}",
                x.s_id, x.s_idx, context_idx, q_pos, s_pos, safe_k, kmer, diag, hits
            ),
        );
    }
}

/// No NCBI counterpart (diagnostics only): the trace line, the counters and the debug window's
/// line of the extension `ungapped` of the seed at query offset `q_off` and chunk offset `s_off`.
#[cold]
#[inline(never)]
fn observe_extension(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    q_off: usize,
    s_off: usize,
    context_idx: usize,
    off_found: bool,
    ungapped: &UngappedData,
) {
    let scan = x.scan;
    let ctx = &scan.query_contexts[context_idx];
    let cutoff_score = scan.cutoff_scores[context_idx];
    let accepted = off_found || ungapped.score >= cutoff_score;
    let (q_pos, s_pos) = (q_off - ctx.query_offset as usize, s_off + x.chunk.offset);
    if scan.blastn_trace_enabled {
        // The hit's context-relative range, NCBI's `Int4` one (below 0 for a hit that starts
        // left of its context).
        let qs = (ungapped.q_start as isize - ctx.query_offset as isize) as i32;
        let qe = qs + ungapped.length as i32;
        let ss = ungapped.s_start.saturating_add(x.chunk.offset);
        let se = (ungapped.s_start + ungapped.length).saturating_add(x.chunk.offset);
        if blastn_trace::should_trace_range(
            "ungapped",
            context_idx as u32,
            x.s_idx,
            x.s_id,
            qs,
            qe,
            ss,
            se,
            ctx.len,
            ctx.frame,
        ) {
            blastn_trace::log(
                "ungapped",
                format!(
                    "subject={}({}) context={} seed=({}, {}) ungapped=q{}..{} s{}..{} raw_score={} cutoff={} x_dropoff={} off_found={} accepted={}",
                    x.s_id,
                    x.s_idx,
                    context_idx,
                    q_pos,
                    s_pos,
                    qs,
                    qe,
                    ss,
                    se,
                    ungapped.score,
                    cutoff_score,
                    scan.x_dropoff_scores[context_idx],
                    off_found,
                    accepted
                ),
            );
        }
    }
    if scan.debug_enabled {
        *if accepted {
            &mut *state.dbg_gapped_attempted
        } else {
            &mut *state.dbg_ungapped_low
        } += 1;
    }
    if scan.debug_mode && in_debug_window(scan, q_pos, s_pos) {
        if accepted {
            crate::report::ostream::diag_line!(
                "[DEBUG WINDOW] Seed at q={}, s={} -> COLLECT UNGAPPED (score={}, len={})",
                q_pos,
                s_pos,
                ungapped.score,
                ungapped.length
            );
        } else {
            crate::report::ostream::diag_line!(
                "[DEBUG WINDOW] Seed at q={}, s={} SKIPPED: ungapped_score={} < {}",
                q_pos,
                s_pos,
                ungapped.score,
                scan.min_ungapped_score
            );
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:728-766,900-938
/// The seed at query offset `q_off` (an offset of the concatenated query, as NCBI's) and chunk
/// offset `s_off` that is ready for its extension: its context, the context's bound, the ungapped
/// extension, the cutoff test and the save of the initial hit. Returns the end of the saved hit in
/// the chunk, or `None` for a seed that saves none. `off_found` (an off-diagonal hit) saves the
/// extension whatever its score, so the bound is not asked. With LOSAT_X_BNFLANKS (`seed_batch`)
/// the bound of the context is asked with what the seed can reach on the word's flanks (`reach`),
/// without it with the flanks unpacked for this seed (`seed_rejected`). Not inlined: the loop of
/// `word_hits` keeps no value for it.
#[inline(never)]
fn extend_hit<const DIAGNOSTICS: bool, const SEVERAL: bool>(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    q_off: usize,
    s_off: usize,
    off_found: bool,
    reach: SeedReach,
) -> Option<usize> {
    let scan = x.scan;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:900-903
    let context_idx = scan.query_context_index.context_for_offset(q_off);
    let cutoff_score = scan.cutoff_scores[context_idx];
    if let (Some(bound), false) = (scan.seed_bound, off_found) {
        let x_dropoff = scan.x_dropoff_scores[context_idx];
        let rejected = if scan.seed_batch.is_some() {
            bound.context_rejects(reach, x_dropoff, cutoff_score)
        } else {
            bound.thresholds(x_dropoff, cutoff_score).is_some()
                && seed_rejected::<SEVERAL>(x, q_off, s_off, context_idx, cutoff_score)
        };
        if DIAGNOSTICS && scan.seed_batch.is_some() {
            bound.note(if rejected {
                SeedFate::Context
            } else {
                SeedFate::Extended
            });
        }
        if rejected {
            if DIAGNOSTICS && scan.debug_enabled {
                *state.dbg_ungapped_low += 1;
            }
            return None;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:740-749
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:268-269
    // NCBI's `query` is the concatenated query and `q_off` an offset in it (na_ungapped.c:164-206
    // too): a walk that does not stop at the context's sentinel (a raw X-drop of 2^30 or more)
    // reads the contexts before it.
    let timing = scan.timing_ref.filter(|_| DIAGNOSTICS);
    let start = timing.map(|_| std::time::Instant::now());
    let ungapped = extend_seed::<SEVERAL>(x, q_off, s_off, context_idx);
    if let (Some(start), Some(timing)) = (start, timing) {
        let elapsed_ns = start.elapsed().as_nanos() as u64;
        timing
            .ungapped_ns
            .fetch_add(elapsed_ns, std::sync::atomic::Ordering::Relaxed);
        timing
            .ungapped_calls
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        // No NCBI counterpart: a search of the chunk again takes the count back (`diag_spec.rs`).
        let batch = if SEVERAL {
            scan.query_batches.of(context_idx)
        } else {
            0
        };
        state.hash::<SEVERAL>(batch).note_extended();
        state.scan_pause_ns = state.scan_pause_ns.saturating_add(elapsed_ns);
    }
    if DIAGNOSTICS {
        observe_extension(x, state, q_off, s_off, context_idx, off_found, &ungapped);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:752
    if !(off_found || ungapped.score >= cutoff_score) {
        return None;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3824 - init_hsp_array is
    // sorted by score DESCENDING
    // `UngappedHit::saved` holds NCBI's saving of the hit (`BLAST_SaveInitialHit`) and its offsets
    // in the context (`s_AdjustInitialHSPOffsets`, a negative `Int4` start for a hit that starts
    // left of its context).
    let ctx = &scan.query_contexts[context_idx];
    x_push_ungapped(
        state.ungapped_hits,
        UngappedHit::saved(context_idx as u32, ctx, q_off, s_off, &ungapped),
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:757-758
    Some(ungapped.s_start + ungapped.length)
}

/// The lookup hits `matches` of the subject word `kmer` at chunk offset `s_off`, in the table's
/// order (`q_off_1 == 0` is skipped): for each hit its diagonal, the diagonal's last hit and the
/// `last_hit` test, in two-hit mode the off-diagonal search of the single word
/// (`pair_extend::off_diagonal_found`; NCBI's `s_TypeOfWord` returns a single word with nothing
/// extended here, na_ungapped.c:531), the bound of the seeds under the batch's thresholds
/// (LOSAT_X_BNFLANKS, `ScanBatch::seed_batch`), for a hit it does not reject the context and the
/// extension (`extend_hit`), and the diagonal update.
///
/// The subject's letters on each side of the word are unpacked at the first hit that asks the
/// bound (`SeedBound::flanks`) and serve the word's other hits. A seed whose exact extension
/// cannot reach the cutoff fails as its extension would (without a found off-diagonal hit, a hit
/// is saved only at the cutoff): with the diagonal update of a hit that is not ready, the same
/// as that of a failed extension.
///
/// One body for NCBI's two functions (`TABLE`: `ARRAY` for `s_BlastnDiagTableExtendInitialHit`,
/// `HASH` and `HASH_SPEC` for `s_BlastnDiagHashExtendInitialHit`), for a window (`TWO_HITS`) and
/// without one, and with the diagnostics (`DIAGNOSTICS`, `scan_na_lookup`), so that a loop holds no
/// value of the others.
///
/// On a hash searched without the one-thread history (`HASH_SPEC`) every hit that read its diagonal
/// asks `DiagHashTable::decided`, before any bound: a rejected hit is noted there, and in the second
/// scan of a sequence (`is_verify`) the hits of the buckets that are not in question are rejected
/// there. A hit that passes inserts what it inserts on any other table, whether its extension or a
/// bound decided it, and the insert keeps what the check in ordinal order needs
/// (`insert_first`, `insert_spec`). So a bound changes neither the hits that are compared nor what
/// is handed over.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:631-775
/// (`s_BlastnDiagTableExtendInitialHit`) and :799-944 (`s_BlastnDiagHashExtendInitialHit`)
#[inline(always)]
fn word_hits<const TABLE: u8, const TWO_HITS: bool, const DIAGNOSTICS: bool>(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    s_off: usize,
    kmer: u64,
    matches: &[u32],
) {
    let scan = x.scan;
    let safe_k = scan.safe_k;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:656,674
    let s_off_pos = s_off + x.diag_offset as usize;
    let s_end_pos = s_off_pos + safe_k;
    let bound = scan.seed_bound.zip(scan.seed_batch);
    let mut flanks = None;
    // No NCBI counterpart: whether the table is in the second scan of a sequence (`diag_spec.rs`).
    let verify = match TABLE {
        HASH_SPEC => state.diag_hash.is_verify(),
        HASHES => (state.hash::<true>(state.searched.first())).is_verify(),
        _ => false,
    };
    for &q_off_1 in matches {
        if DIAGNOSTICS && scan.debug_enabled {
            *state.dbg_seeds_found += 1;
        }
        if q_off_1 == 0 {
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1415
        let q_off = q_off_1 as usize - 1;
        // The hit goes to the hash of its context's batch, and nowhere when that is not searched now.
        let batch = if TABLE == HASHES {
            let context_idx = scan.query_context_index.context_for_offset(q_off);
            let batch = scan.query_batches.of(context_idx);
            if !state.searched.has(batch) {
                continue;
            }
            batch
        } else {
            0
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:663-664
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:828-829
        // `q_off` is the concatenated query offset of the lookup table, not the offset in a
        // context: the diagonal in the coordinates of the whole block keeps NCBI's two-hit
        // `last_hit` history across the contexts.
        let diag = if TABLE != ARRAY {
            s_off as isize - q_off as isize
        } else {
            (s_off as isize + scan.diag_array_length - q_off as isize) & scan.diag_mask
        };
        if DIAGNOSTICS {
            observe_seed(x, state, q_off, s_off, diag, kmer, matches.len());
        }
        let (last_hit, hit_saved) = if TABLE != ARRAY {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:833-836
            // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): the same decisions without the walk
            // of a bucket below the bound.
            let table = match TABLE {
                HASHES => state.hash::<true>(batch),
                _ => &mut *state.diag_hash,
            };
            let (level, saved) = if x.x_lv_ref {
                table.retrieve_below(diag as i32, &scan.x_lv_seeds, s_off_pos)
            } else {
                table.retrieve(diag as i32)
            }
            .map_or((0, false), |(level, _hit_len, saved)| (level, saved));
            // No NCBI counterpart: on a table searched without the one-thread history the hit is
            // noted for the check in ordinal order (`diag_spec.rs`; no test on any other table).
            let level = match TABLE {
                HASH_SPEC | HASHES => {
                    table.decided::<false>(verify, diag as i32, s_off_pos as i32, level)
                }
                _ => table.decided::<true>(verify, diag as i32, s_off_pos as i32, level),
            };
            (level, saved)
        } else {
            let entry = &state.hit_level_array[diag as usize];
            (entry.last_hit, entry.flag != 0)
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:671-672
        // Only a hit before the diagonal's last hit is skipped here (NCBI tests no mask here).
        if (s_off_pos as i32) < last_hit {
            continue;
        }

        let mut off_found = false;
        let mut hit_ready = true;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:674-717 (the diagonal
        // array's) and :841-886 (the hash's)
        if TWO_HITS && (hit_saved || s_end_pos as i32 - scan.window_size as i32 > last_hit) {
            off_found = pair_extend::off_diagonal_found(pair_extend::OffDiagonal {
                use_array_indexing: TABLE == ARRAY,
                window_size: scan.window_size,
                scan_range: scan.scan_range,
                word_length: safe_k,
                diag_array_length: scan.diag_array_length,
                diag_mask: scan.diag_mask,
                diag_array_size: scan.diag_array_size,
                hit_level_array: state.hit_level_array,
                hit_len_array: state.hit_len_array,
                diag_hash: match TABLE {
                    HASHES => of_batch(&mut *state.diag_hash, &mut *state.more_hashes, batch),
                    _ => &mut *state.diag_hash,
                },
                diag,
                s_off_pos,
                s_end_pos,
            });
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:713-716
            hit_ready = off_found;
        }

        // The end of the hit saved on this diagonal.
        let mut saved = None;
        if hit_ready {
            let mut reach = SeedReach::UNKNOWN;
            let mut rejected = false;
            if let (Some((bound, thresholds)), false) = (bound, off_found) {
                let flanks = *flanks
                    .get_or_insert_with(|| bound.flanks(x.search_seq_packed, s_off, x.s_len));
                (rejected, reach) = if TABLE == HASHES {
                    let context_idx = scan.query_context_index.context_for_offset(q_off);
                    BatchQuery::of::<true>(
                        scan.query_batches,
                        scan.encoded_query_concat_blastna,
                        context_idx,
                    )
                    .batch_rejects(bound, thresholds, q_off, flanks)
                } else {
                    bound.batch_rejects(
                        thresholds,
                        scan.encoded_query_concat_blastna,
                        q_off,
                        flanks,
                    )
                };
                if DIAGNOSTICS && rejected {
                    bound.note(SeedFate::Batch);
                    if scan.debug_enabled {
                        *state.dbg_ungapped_low += 1;
                    }
                }
            }
            if !rejected {
                saved = if TABLE == HASHES {
                    extend_hit::<DIAGNOSTICS, true>(x, state, q_off, s_off, off_found, reach)
                } else {
                    extend_hit::<DIAGNOSTICS, false>(x, state, q_off, s_off, off_found, reach)
                };
            }
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:768-772,939-941
        // A saved hit writes its end, flag 1 and hit length 0; any other the word's end, flag 0
        // and the word's length.
        let (level, hit_len) = match saved {
            Some(s_end) => (s_end + x.diag_offset as usize, 0),
            None => (s_end_pos, safe_k),
        };
        if TABLE != ARRAY {
            let (level, hit_len, window) = (level as i32, hit_len as i32, scan.diag_hash_window);
            let (diag, s_off_pos, flag) = (diag as i32, s_off_pos as i32, saved.is_some());
            // (The body of `insert_of`, inlined.)
            let table = match TABLE {
                HASHES => state.hash::<true>(batch),
                _ => &mut *state.diag_hash,
            };
            if TABLE == HASH_SPEC || TABLE == HASHES {
                table.insert_inl::<false>(diag, level, hit_len, flag, s_off_pos, window);
            } else {
                table.insert_inl::<true>(diag, level, hit_len, flag, s_off_pos, window);
            }
        } else {
            let entry = &mut state.hit_level_array[diag as usize];
            entry.last_hit = level as i32;
            entry.flag = u8::from(saved.is_some());
            if TWO_HITS {
                state.hit_len_array[diag as usize] = hit_len as u8;
            }
        }
    }
}

/// The diagonal table of `word_hits`: NCBI's array, NCBI's hash, or a one-hit hash searched without
/// the one-thread table's history, which keeps per bucket what the check in ordinal order needs
/// (`DiagHashTable::is_spec`). The array and two-hit tables have no form of their own: they give the
/// same hits whatever came before (`diag_spec.rs`), and the two-hit searches where they would not
/// follow the one-thread table (`ScanBatch::one_table`).
/// `HASHES`: the hashes of several NCBI batches (`query_batches.rs`), with that history or without it:
/// one form, whose hits ask for it.
const ARRAY: u8 = 0;
const HASH: u8 = 1;
const HASH_SPEC: u8 = 2;
const HASHES: u8 = 3;

/// The scan of one subject chunk with a table that is not two-stage and the steps of each seed
/// it finds, in the scan's order: the subject's words (`scan_subject_kmers_with_ranges` with the
/// word length as the lookup word length) and the lookup hits of each word (the direct table, else
/// the na table) with their steps (`word_hits`).
/// The time of the ungapped extensions is taken off the scan's time (`scan_pause_ns`), which
/// LOSAT_TIMING adds up at the end.
///
/// The loop is compiled for each table and window that a search has: the hash that is checked for the
/// one-thread decisions (`HASH_SPEC`) takes one hit only (`unordered_hash` in `subject_passes.rs` and
/// `prelim_subject.rs`). A run with diagnostics, one that counts, traces or times what the scan
/// does (the debug counters and window, LOSAT_TRACE_BLASTN_*, LOSAT_TIMING, LOSAT_X_STATS's seed
/// counts), takes the same steps through a call per word, in one scan for all of them; without
/// them no word and no hit reads or tests any of that.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:995-1011
/// (`s_BlastNaExtendDirect`, :963-1030; the diagonal array's loop, :1012-1028, calls
/// `s_BlastnDiagTableExtendInitialHit`, :631-775, the same way), which hands each pair, with the
/// word length as the lookup word length, to `s_BlastnDiagHashExtendInitialHit` (:799-944)
///
/// EXPERIMENT (LOSAT_X_BNUNITS): `hook` walks the ranges (`x_bnunits::ScanHook`): `()`, the walk
/// of every range, or `Split` (`scan_na_with`). A hook that stops the walk before a segment stops
/// the scan there (no batch to extend: each seed's steps ran when it was found), and the return
/// value says where it stopped. Only a chunk in the strips stage's scope gets one
/// (`x_pair_seed_na::scope`: a diagonal hash in one-hit mode), so without diagnostics no other form
/// is compiled for it.
pub(super) fn scan_na_lookup<H: ScanHook>(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    hook: H,
) -> H::Out {
    let scan = x.scan;
    let table = match (scan.use_array_indexing, state.diag_hash.is_spec()) {
        (true, _) => ARRAY,
        _ if scan.query_batches.len() > 1 => HASHES,
        (false, false) => HASH,
        (false, true) => HASH_SPEC,
    };
    if scan.diagnostics
        || scan.timing_enabled
        || scan.seed_bound.is_some_and(SeedBound::counts_seeds)
    {
        return scan_with_diagnostics(x, state, table, hook);
    }
    if H::SPLITS {
        return match (table, scan.two_hits) {
            (HASH, false) => scan_words::<HASH, false, false, H>(x, state, NOT_HANDED_OVER, hook),
            (HASH_SPEC, false) => {
                scan_words::<HASH_SPEC, false, false, H>(x, state, NOT_HANDED_OVER, hook)
            }
            (HASHES, false) => {
                scan_words::<HASHES, false, false, H>(x, state, NOT_HANDED_OVER, hook)
            }
            _ => unreachable!("a scan with a split hook is one-hit on a diagonal hash"),
        };
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:985-992
    match (table, scan.two_hits) {
        (ARRAY, false) => scan_words::<ARRAY, false, false, H>(x, state, NOT_HANDED_OVER, hook),
        (ARRAY, true) => scan_words::<ARRAY, true, false, H>(x, state, NOT_HANDED_OVER, hook),
        (HASH, false) => scan_words::<HASH, false, false, H>(x, state, NOT_HANDED_OVER, hook),
        (HASH, true) => scan_words::<HASH, true, false, H>(x, state, NOT_HANDED_OVER, hook),
        (HASH_SPEC, false) => {
            scan_words::<HASH_SPEC, false, false, H>(x, state, NOT_HANDED_OVER, hook)
        }
        (HASHES, false) => scan_words::<HASHES, false, false, H>(x, state, NOT_HANDED_OVER, hook),
        (HASHES, true) => scan_words::<HASHES, true, false, H>(x, state, NOT_HANDED_OVER, hook),
        _ => unreachable!("a checked hash takes one hit"),
    }
}

/// `word_hits` in one of its forms.
type WordHits = for<'s> fn(&NaScanInputs<'_>, &mut NaScanState<'s>, usize, u64, &[u32]);

/// The `form` of a scan without diagnostics, whose constants name its form of `word_hits`: never
/// called.
const NOT_HANDED_OVER: WordHits = |_, _, _, _, _| unreachable!("a scan without diagnostics");

/// `scan_na_lookup` of a run with diagnostics on the table `table`.
#[cold]
#[inline(never)]
fn scan_with_diagnostics<H: ScanHook>(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    table: u8,
    hook: H,
) -> H::Out {
    let scan = x.scan;
    let scan_start = scan.timing_enabled.then(std::time::Instant::now);
    let word_hits: WordHits = match (table, scan.two_hits) {
        (ARRAY, false) => word_hits::<ARRAY, false, true>,
        (ARRAY, true) => word_hits::<ARRAY, true, true>,
        (HASH, false) => word_hits::<HASH, false, true>,
        (HASH, true) => word_hits::<HASH, true, true>,
        (HASH_SPEC, false) => word_hits::<HASH_SPEC, false, true>,
        (HASHES, false) => word_hits::<HASHES, false, true>,
        (HASHES, true) => word_hits::<HASHES, true, true>,
        _ => unreachable!("a checked hash takes one hit"),
    };
    // One scan for all the forms: with `DIAGNOSTICS` it reads neither of the other two constants.
    let stop = scan_words::<ARRAY, false, true, H>(x, state, word_hits, hook);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
    if let (Some(scan_start), Some(timing)) = (scan_start, scan.timing_ref) {
        let elapsed_ns = scan_start.elapsed().as_nanos() as u64;
        timing.scan_ns.fetch_add(
            elapsed_ns.saturating_sub(state.scan_pause_ns),
            std::sync::atomic::Ordering::Relaxed,
        );
        // No NCBI counterpart: a scan that stopped is counted by the stage that takes the rest of
        // the chunk, and a search of the chunk again takes the count back (`diag_spec.rs`).
        if !H::stopped(&stop) {
            timing
                .scan_calls
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            BatchHashes::note_scan(state.diag_hash, state.more_hashes, state.searched);
        }
    }
    stop
}

/// The words of the chunk in scan order, each with its lookup hits given to `word_hits`: with
/// `DIAGNOSTICS` to `form`, a call per word, without them to the form for `TABLE` and `TWO_HITS`,
/// named here. That form handed over as a value of a generic `Fn` type gave the same steps with
/// 3.5 % more instructions in two searches in two-hit mode, 1.3 % more on the diagonal array and
/// 0.9 % fewer in a blastn-short search of many queries.
fn scan_words<const TABLE: u8, const TWO_HITS: bool, const DIAGNOSTICS: bool, H: ScanHook>(
    x: &NaScanInputs<'_>,
    state: &mut NaScanState<'_>,
    form: WordHits,
    hook: H,
) -> H::Out {
    let scan = x.scan;
    let safe_k = scan.safe_k;
    let use_direct_lookup = scan.use_direct_lookup;
    let pv_direct_lookup_ref = scan.pv_direct_lookup_ref;
    let na_lookup_ref = scan.na_lookup_ref;
    scan_subject_kmers_with_ranges(
        x.search_seq_packed,
        x.s_len,
        safe_k,
        safe_k,
        scan.scan_step,
        x.subject_seq_ranges,
        x.subject_masked,
        select_mb_scan_kind(safe_k, scan.scan_step, x.subject_masked),
        hook,
        move |kmer_start, _s_range, current_kmer| {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
            if DIAGNOSTICS && scan.debug_enabled {
                *state.dbg_total_s_positions += 1;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:41-79
            let matches: &[u32] = if use_direct_lookup {
                pv_direct_lookup_ref.map_or(&[], |table| table.get_hits_checked(current_kmer))
            } else {
                na_lookup_ref.map_or(&[], |table| table.get_hits_checked(current_kmer))
            };
            if !matches.is_empty() {
                if DIAGNOSTICS {
                    form(x, state, kmer_start, current_kmer, matches);
                } else {
                    word_hits::<TABLE, TWO_HITS, false>(
                        x,
                        state,
                        kmer_start,
                        current_kmer,
                        matches,
                    );
                }
            }
        },
    )
}
