//! Opt-in adapter of the shared occupied-pair experiment to ordinary AA tables.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:79-132
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:446-606
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-607
//! The original lookup remains available for bounded, uncommitted-block fallback.
//! It is included in RSS; this experiment does not claim to have replaced its memory.

use super::{BlastAaLookupTable, XCell, XHit};
use crate::algorithm::common::x_pair_join::{
    Endpoint, PairIndex, PairLimits, PairScratch, INVALID_WORD,
};
use crate::config::ScoringMatrix;
use crate::utils::matrix::protein_score;
use std::cell::{Cell, RefCell};
use std::ops::{Deref, DerefMut};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};
use std::time::Instant;

// No NCBI counterpart: experiment resource bounds, all independent of database size.
const INDEX_BYTES: usize = 12 * 1024 * 1024;
const INPUT_BYTES: usize = 4 * 1024 * 1024;
const LIVE_BYTES: u64 = 32 * 1024 * 1024;
const SCRATCH_BYTES: usize = 1024 * 1024;
const BLOCK_WORDS: usize = 256;
const WINDOW: u32 = 40;
const LIMITS: PairLimits = PairLimits {
    max_index_bytes: INDEX_BYTES,
    max_scratch_bytes: SCRATCH_BYTES,
    max_probe_steps: 8_000_000,
};

thread_local! {
    // No NCBI counterpart: at most one 1-MiB-bounded endpoint work area per worker.
    // First allocation is inside the search; subsequent subjects reuse its capacity.
    static PAIR_SCRATCH: RefCell<Option<PairScratch>> = const { RefCell::new(None) };
    static PAIR_SCRATCH_BUSY: Cell<bool> = const { Cell::new(false) };
}

// No NCBI counterpart: take the owned scratch out of TLS while callbacks run.
// A nested scan declines rather than allocating a second work area. Drop returns
// the allocation after success, early return, or unwinding, without a live TLS borrow.
struct ScratchLease(Option<PairScratch>);
impl ScratchLease {
    fn acquire() -> Option<Self> {
        if PAIR_SCRATCH_BUSY.with(|busy| busy.replace(true)) {
            return None;
        }
        let kept = PAIR_SCRATCH.with(|slot| slot.borrow_mut().take());
        match kept.or_else(|| PairScratch::new(LIMITS).ok()) {
            Some(scratch) => Some(Self(Some(scratch))),
            None => {
                PAIR_SCRATCH_BUSY.with(|busy| busy.set(false));
                None
            }
        }
    }
}
impl Deref for ScratchLease {
    type Target = PairScratch;
    fn deref(&self) -> &Self::Target {
        self.0.as_ref().expect("live pair scratch lease")
    }
}
impl DerefMut for ScratchLease {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.0.as_mut().expect("live pair scratch lease")
    }
}
impl Drop for ScratchLease {
    fn drop(&mut self) {
        PAIR_SCRATCH.with(|slot| *slot.borrow_mut() = self.0.take());
        PAIR_SCRATCH_BUSY.with(|busy| busy.set(false));
    }
}

static LIVE: AtomicU64 = AtomicU64::new(0);
static PEAK_LIVE: AtomicU64 = AtomicU64::new(0);
static BUILDS: AtomicU64 = AtomicU64::new(0);
static DECLINED: AtomicU64 = AtomicU64::new(0);
static BUILD_NS: AtomicU64 = AtomicU64::new(0);
static BUILD_PAIRS: AtomicU64 = AtomicU64::new(0);
static BUILD_PAYLOAD: AtomicU64 = AtomicU64::new(0);
static BUILD_INPUT: AtomicU64 = AtomicU64::new(0);

// No NCBI counterpart: counters are used only by the separate diagnostic runs.
struct Counts {
    calls: AtomicU64,
    blocks_ok: AtomicU64,
    fallback_blocks: AtomicU64,
    raw_hits_success: AtomicU64,
    raw_hits_fallback: AtomicU64,
    endpoints: AtomicU64,
    probes: AtomicU64,
    nodes: AtomicU64,
    work: AtomicU64,
    scan_ns: AtomicU64,
    scratch_peak: AtomicU64,
    profile_hits: AtomicU64,
    profile_kept: AtomicU64,
    profile_calls: AtomicU64,
}

impl Counts {
    const fn new() -> Self {
        Self {
            calls: AtomicU64::new(0),
            blocks_ok: AtomicU64::new(0),
            fallback_blocks: AtomicU64::new(0),
            raw_hits_success: AtomicU64::new(0),
            raw_hits_fallback: AtomicU64::new(0),
            endpoints: AtomicU64::new(0),
            probes: AtomicU64::new(0),
            nodes: AtomicU64::new(0),
            work: AtomicU64::new(0),
            scan_ns: AtomicU64::new(0),
            scratch_peak: AtomicU64::new(0),
            profile_hits: AtomicU64::new(0),
            profile_kept: AtomicU64::new(0),
            profile_calls: AtomicU64::new(0),
        }
    }
}
static COUNTS: [Counts; 4] = [Counts::new(), Counts::new(), Counts::new(), Counts::new()];

// No NCBI counterpart: explicit opt-in, read once per process; never a strict-set switch.
pub(crate) fn enabled() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var("LOSAT_X_PAIR_JOIN").ok().as_deref() == Some("1"))
}

// No NCBI counterpart: the original scanner's isolation census, not a fast path.
pub(crate) fn profile_enabled() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var("LOSAT_PAIR_PROFILE").ok().as_deref() == Some("1"))
}

fn diagnostic() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| {
        profile_enabled() || std::env::var("LOSAT_TIMING").ok().as_deref() == Some("1")
    })
}

// No NCBI counterpart: a reservation bounds concurrent index construction and live indexes.
struct Reservation(u64);
impl Reservation {
    fn new() -> Option<Self> {
        let bytes = (INDEX_BYTES + INPUT_BYTES + SCRATCH_BYTES) as u64;
        let old = LIVE
            .fetch_update(Ordering::Relaxed, Ordering::Relaxed, |n| {
                n.checked_add(bytes).filter(|&v| v <= LIVE_BYTES)
            })
            .ok()?;
        PEAK_LIVE.fetch_max(old + bytes, Ordering::Relaxed);
        Some(Self(bytes))
    }
    fn shrink(&mut self, bytes: usize) {
        let bytes = bytes as u64;
        debug_assert!(bytes <= self.0);
        LIVE.fetch_sub(self.0 - bytes, Ordering::Relaxed);
        self.0 = bytes;
    }
}
impl Drop for Reservation {
    fn drop(&mut self) {
        LIVE.fetch_sub(self.0, Ordering::Relaxed);
    }
}

// No NCBI counterpart: shared immutable query index, with global-to-local coordinate bias.
pub(crate) struct PairLookup {
    index: PairIndex,
    q_base: u32,
    _reservation: Reservation,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:79-132
// Eligibility follows the original inclusive lookup locations and five-bit letter test.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:446-543
// Original cell order is source-word order, then insertion order within that source.
pub(crate) fn build(
    query: &[u8],
    locations: &[(i32, i32)],
    threshold: i32,
    matrix: ScoringMatrix,
    word_length: usize,
) -> Option<Arc<PairLookup>> {
    if !enabled() || word_length != 3 || matrix != ScoringMatrix::Blosum62 || threshold < 0 {
        return None;
    }
    let start = diagnostic().then(Instant::now);
    let result = build_inner(query, locations, threshold);
    if diagnostic() {
        BUILD_NS.fetch_add(
            start.unwrap().elapsed().as_nanos() as u64,
            Ordering::Relaxed,
        );
        if result.is_some() {
            BUILDS.fetch_add(1, Ordering::Relaxed);
        } else {
            DECLINED.fetch_add(1, Ordering::Relaxed);
        }
    }
    result
}

fn build_inner(query: &[u8], locations: &[(i32, i32)], threshold: i32) -> Option<Arc<PairLookup>> {
    let mut first = usize::MAX;
    let mut last = 0usize;
    for &(from, to) in locations {
        let (from, to) = (usize::try_from(from).ok()?, usize::try_from(to).ok()?);
        if to >= query.len() {
            return None;
        }
        if to.checked_sub(from).is_some_and(|d| d >= 2) {
            first = first.min(from);
            last = last.max(to - 2);
        }
    }
    if first == usize::MAX {
        return None;
    }
    let span = last.checked_sub(first)?.checked_add(1)?;
    // words + eligible + insertion/order + sorting positions, before the core owns its copies.
    let input_bytes = span.checked_mul(11)?;
    if input_bytes > INPUT_BYTES || last > u32::MAX as usize {
        return None;
    }
    let mut reservation = Reservation::new()?;
    let mut words = vec![INVALID_WORD; span];
    let mut eligible = vec![0u8; span];
    let mut insertion = vec![0u32; span];
    let mut positions = Vec::with_capacity(span);
    let mut ordinal = 0u32;
    for &(from, to) in locations {
        let (from, to) = (from as usize, to as usize);
        if to < from + 2 {
            continue;
        }
        for q in from..=to - 2 {
            let a = &query[q..q + 3];
            if a.iter().any(|&x| x >= 32) {
                continue;
            }
            // NCBI's five-bit words allow 28..31; the 28-letter scoring index does not.
            // Decline the whole sidecar rather than silently deleting an eligible word.
            if a.iter().any(|&x| x >= 28) {
                return None;
            }
            let local = q - first;
            // Repeated lookup locations have duplicate raw events; this prototype declines them.
            if eligible[local] != 0 {
                return None;
            }
            words[local] = word(a);
            eligible[local] = 1;
            insertion[local] = ordinal;
            ordinal += 1;
            positions.push(local as u32);
        }
    }
    positions.sort_unstable_by_key(|&q| (words[q as usize], insertion[q as usize]));
    for (rank, &q) in positions.iter().enumerate() {
        insertion[q as usize] = rank as u32;
    }
    let mut matrix = [[0i32; 28]; 28];
    for (q, row) in matrix.iter_mut().enumerate() {
        for (s, cell) in row.iter_mut().enumerate() {
            *cell = protein_score(ScoringMatrix::Blosum62, q as u8, s as u8);
        }
    }
    let index = PairIndex::build(
        &words, &eligible, &insertion, &matrix, threshold, WINDOW, LIMITS,
    )
    .ok()?;
    let stats = index.stats();
    if diagnostic() {
        BUILD_PAIRS.fetch_add(stats.query_pairs, Ordering::Relaxed);
        BUILD_PAYLOAD.fetch_max(stats.index_payload_bytes as u64, Ordering::Relaxed);
        BUILD_INPUT.fetch_max(input_bytes as u64, Ordering::Relaxed);
    }
    drop((words, eligible, insertion, positions));
    reservation.shrink(stats.index_payload_bytes);
    Some(Arc::new(PairLookup {
        index,
        q_base: first as u32,
        _reservation: reservation,
    }))
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:81-96
#[inline]
fn word(a: &[u8]) -> u16 {
    ((a[0] as u16) << 10) | ((a[1] as u16) << 5) | a[2] as u16
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96-114
// A compact table uses its presence-vector rank; both tables retain the original cell's order.
fn hits<'a, K: XCell>(lookup: &'a BlastAaLookupTable<K>, rank: &[u32], key: usize) -> &'a [K::Hit] {
    let pi = key >> 5;
    let bit = 1u32 << (key & 31);
    if lookup.pv.get(pi).is_none_or(|&p| p & bit == 0) {
        return &[];
    }
    let cell = if rank.is_empty() {
        key
    } else {
        rank[pi] as usize + (lookup.pv[pi] & (bit - 1)).count_ones() as usize
    };
    lookup.backbone[cell].hits(&lookup.overflow)
}

// No NCBI counterpart: standard integer domain of the isolation equivalence argument.
pub(crate) fn fits(query_length: i32, length: usize, window: i32, word_size: i32) -> bool {
    query_length > 0
        && window == WINDOW as i32
        && word_size == 3
        && length >= 3
        && length < (1usize << 28)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-512
// Counts neighbours using the unchanged complete event stream; it changes no search state.
pub(crate) fn profile<K: XCell>(
    mode: usize,
    lookup: &BlastAaLookupTable<K>,
    rank: &[u32],
    subject: &[u8],
    length: usize,
    window: i32,
) {
    if !profile_enabled() || !fits(lookup.query_length, length, window, lookup.word_length) {
        return;
    }
    let cells = (lookup.query_length as usize + window as usize).next_power_of_two();
    // Diagnostic scratch is bounded too; long-query census declines rather than masking memory cost.
    if cells > 1 << 20 {
        return;
    }
    let mut previous = vec![-1i32; cells];
    let mut kept = vec![false; cells];
    let mut total = 0u64;
    let mut retained = 0u64;
    for s in 0..=length - 3 {
        for &hit in hits(lookup, rank, word(&subject[s..s + 3]) as usize) {
            let q = hit.q() as usize;
            let d = q.wrapping_sub(s) & (cells - 1);
            let close = previous[d] >= 0 && (s as i32 - previous[d]) < window;
            if close {
                retained += 1 + u64::from(!kept[d]);
            }
            previous[d] = s as i32;
            kept[d] = close;
            total += 1;
        }
    }
    let c = &COUNTS[mode];
    c.profile_hits.fetch_add(total, Ordering::Relaxed);
    c.profile_kept.fetch_add(retained, Ordering::Relaxed);
    c.profile_calls.fetch_add(1, Ordering::Relaxed);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-607
// Completes each block before emitting in the reference order. The caller owns the original
// two-hit state and extension. Full-cell fallback is used only for an uncommitted block.
pub(crate) fn scan<K: XCell>(
    mode: usize,
    lookup: &BlastAaLookupTable<K>,
    rank: &[u32],
    subject: &[u8],
    length: usize,
    window: i32,
    mut emit: impl FnMut(u32, u32),
) -> bool {
    if !fits(lookup.query_length, length, window, lookup.word_length) {
        return false;
    }
    let Some(pair) = lookup.x_pair.as_ref() else {
        return false;
    };
    if subject.len() < length || subject[..length].iter().any(|&a| a >= 28) {
        return false;
    }
    let c = &COUNTS[mode];
    let diag = diagnostic();
    let start = diag.then(Instant::now);
    let Some(mut scratch) = ScratchLease::acquire() else {
        return false;
    };
    let nwords = length - 2;
    let halo = window as usize - 1;
    let mut words = Vec::with_capacity(BLOCK_WORDS + 2 * halo);
    let mut eligible = Vec::with_capacity(BLOCK_WORDS + 2 * halo);
    for begin in (0..nwords).step_by(BLOCK_WORDS) {
        let end = nwords.min(begin + BLOCK_WORDS);
        let left = begin.saturating_sub(halo);
        let right = nwords.min(end + halo);
        words.clear();
        words.extend((left..right).map(|s| word(&subject[s..s + 3])));
        eligible.clear();
        eligible.resize(words.len(), 1u8);
        let raw = if diag {
            (begin..end)
                .map(|s| hits(lookup, rank, word(&subject[s..s + 3]) as usize).len() as u64)
                .sum()
        } else {
            0
        };
        match pair
            .index
            .scan_block(&words, &eligible, begin - left, end - left, &mut scratch)
        {
            Ok(endpoints) => {
                if diag {
                    c.blocks_ok.fetch_add(1, Ordering::Relaxed);
                    c.raw_hits_success.fetch_add(raw, Ordering::Relaxed);
                    c.endpoints
                        .fetch_add(endpoints.len() as u64, Ordering::Relaxed);
                }
                for &Endpoint { q, s } in endpoints {
                    emit(q + pair.q_base, s + left as u32);
                }
            }
            Err(_) => {
                if diag {
                    c.fallback_blocks.fetch_add(1, Ordering::Relaxed);
                    c.raw_hits_fallback.fetch_add(raw, Ordering::Relaxed);
                }
                for s in begin..end {
                    for &hit in hits(lookup, rank, word(&subject[s..s + 3]) as usize) {
                        emit(hit.q() as u32, s as u32);
                    }
                }
            }
        }
        if diag {
            let stats = scratch.stats();
            c.probes
                .fetch_add(stats.subject_pair_probes, Ordering::Relaxed);
            c.nodes.fetch_add(stats.trie_nodes, Ordering::Relaxed);
            c.work.fetch_add(stats.work_units, Ordering::Relaxed);
        }
    }
    if diag {
        c.calls.fetch_add(1, Ordering::Relaxed);
        c.scan_ns.fetch_add(
            start.unwrap().elapsed().as_nanos() as u64,
            Ordering::Relaxed,
        );
        c.scratch_peak.fetch_max(
            (scratch.payload_bytes() + words.capacity() * 2 + eligible.capacity()) as u64,
            Ordering::Relaxed,
        );
    }
    true
}

// No NCBI counterpart: JSON diagnostics, never read by a search decision.
pub(crate) fn print_summary() {
    if !diagnostic() || !(enabled() || profile_enabled()) {
        return;
    }
    let get = |v: &AtomicU64| v.load(Ordering::Relaxed);
    eprintln!("[PAIR_BUILD] {{\"builds\":{},\"declined\":{},\"build_ns\":{},\"query_pairs\":{},\"index_payload_peak\":{},\"input_payload_peak\":{},\"reserved_live_peak\":{}}}",
        get(&BUILDS), get(&DECLINED), get(&BUILD_NS), get(&BUILD_PAIRS), get(&BUILD_PAYLOAD), get(&BUILD_INPUT), get(&PEAK_LIVE));
    for (name, c) in ["blastp", "blastx", "tblastn", "tblastx"]
        .iter()
        .zip(&COUNTS)
    {
        if get(&c.calls) != 0 {
            eprintln!("[PAIR_JOIN] {{\"mode\":\"{}\",\"scan_calls\":{},\"blocks_ok\":{},\"fallback_blocks\":{},\"raw_hits_success\":{},\"raw_hits_fallback\":{},\"unique_endpoints\":{},\"subject_pair_probes\":{},\"trie_nodes\":{},\"work_units\":{},\"scan_ns\":{},\"scratch_payload_peak\":{}}}",
                name, get(&c.calls), get(&c.blocks_ok), get(&c.fallback_blocks), get(&c.raw_hits_success), get(&c.raw_hits_fallback), get(&c.endpoints), get(&c.probes), get(&c.nodes), get(&c.work), get(&c.scan_ns), get(&c.scratch_peak));
        }
        if get(&c.profile_calls) != 0 {
            eprintln!("[PAIR_PROFILE] {{\"mode\":\"{}\",\"scan_calls\":{},\"raw_hits\":{},\"nonisolated_hits\":{}}}",
                name, get(&c.profile_calls), get(&c.profile_hits), get(&c.profile_kept));
        }
    }
}

#[cfg(test)]
#[path = "x_pair_seed_tests.rs"]
mod tests;
