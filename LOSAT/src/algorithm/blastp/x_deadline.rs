//! Opt-in BLASTP experiment. The stored coordinate is T-W, in a signed
//! 31-bit field. Thus ordinary entries (including 0 and -W) and the input of
//! every callback already have the native representation. Only a callback
//! which sets the flag needs a conversion. No lookup offsets are narrowed.
//!
//! A different mode can see this ring only at a whole-subject boundary.
//! The next base is at least previous base + length + W, or a cleared ring.
//! Even a stale suppression in either encoding is expired then. Masked walks
//! with nonmonotone offsets are excluded, including their unmasked subjects.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
use super::*;

// BLASTP-only subset of LOSAT e1e1e4e8014e98844135e0ecf9e9420329d10ba5.
// No NCBI counterpart. D is the narrow mask, GA the extended BLASTP mask.
#[inline]
fn selected() -> u8 {
    static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("LOSAT_X_DEADLINE").as_deref() {
        Ok("d") => 1,
        Ok("ga") => 2,
        _ => 0,
    })
}
#[inline]
pub(crate) fn gd_amino() -> bool {
    selected() == 2
}

// No NCBI counterpart. Only count routes between preliminary-stage boundaries.
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
static TALLY: [[AtomicU64; 3]; 6] = [const { [const { AtomicU64::new(0) }; 3] }; 6];
#[inline]
pub(crate) fn route<const I: usize>(hits: u64, cand: u64) {
    static ENABLED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *ENABLED.get_or_init(|| std::env::var("LOSAT_TIMING").as_deref() == Ok("1")) {
        TALLY[I][0].fetch_add(1, Relaxed);
        TALLY[I][1].fetch_add(hits, Relaxed);
        TALLY[I][2].fetch_add(cand, Relaxed);
    }
}
pub(crate) fn flush() {
    for (name, t) in [
        "avx2-stored",
        "avx2-native",
        "scalar",
        "flat",
        "compressed",
        "fallback",
    ]
    .iter()
    .zip(&TALLY)
    {
        let scans = t[0].swap(0, Relaxed);
        if scans > 0 {
            eprintln!(
                "[ROUTE] mode={name} walks={scans} hits={} candidates={}",
                t[1].swap(0, Relaxed),
                t[2].swap(0, Relaxed)
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
// Require a positive two-hit window, a valid word and headroom in the
// signed 31-bit field even after an extension. Check the entire walk.
#[inline]
pub(crate) fn gd_fits(offset: i32, n: usize, word: i32, window: i32) -> bool {
    (2..=7).contains(&word)
        && window > word
        && offset >= window
        && n >= word as usize
        && n < (1usize << 30)
        && i64::from(offset) + n as i64 + 2 * i64::from(window) < (1i64 << 30)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// BIASED: stored coordinate T-W. NATIVE: represent the same predicate by
// shifting the comparison threshold for a suppressed hit. This version can
// share a live ring with unmodified walkers. A candidate is always native.
#[inline(always)]
fn gd_transition<const BIASED: bool>(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    let last = ((raw << 1) as i32) >> 1;
    let flag_mask = (raw as i32) >> 31;
    let limit = if BIASED {
        h - window
    } else {
        h - (window & !flag_mask)
    };
    let keep = last > limit;
    let candidate = keep & (last <= h - word) & (flag_mask == 0);
    (if keep { raw } else { h as u32 }, candidate)
}

#[cfg(test)]
#[inline(always)]
pub(crate) fn gd_step(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    gd_transition::<true>(raw, h, word, window)
}

#[inline(always)]
pub(crate) fn gd_native(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    gd_transition::<false>(raw, h, word, window)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
// Only BLASTP calls this wrapper. Unmodified scans in other programs still call x_scan_two_hit.
#[inline]
pub(crate) fn scan<K: XCell, F>(
    whole: bool,
    d_task: bool,
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    n: usize,
    entries: &mut [DiagStruct],
    mask: i32,
    offset: i32,
    window: i32,
    word: i32,
    mut candidate: F,
) where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    #[cfg(target_arch = "x86_64")]
    let d = selected() == 1
        && whole
        && d_task
        && window == 40
        && word == 3
        && n <= 5_000_000
        && x_cross_available()
        && x_bp_table_mode(x_diag_mode(), lookup) == XDiagMode::Avx2DeferMasked;
    #[cfg(not(target_arch = "x86_64"))]
    let d = false;
    let _ = d_task;
    if (d || gd_amino()) && gd_fits(offset, n, word, window) {
        let table = &mut XDiagTable::new(entries, mask);
        #[cfg(target_arch = "x86_64")]
        if x_cross_available() && x_bp_table_ratio(lookup).0 >= x_bp_masked_min() {
            let test = XDiagTest {
                diag_offset: offset,
                window,
                word_size: word,
                prefetch: X_PREFETCH_DISTANCE,
            };
            // SAFETY: checked features and signed headroom, padded lookup cells,
            // and the same distinct coordinates as the original per-cell loop.
            unsafe {
                if whole {
                    let c = gd_vectors::<4, _, _>(lookup, subject, n, table, test, &mut candidate);
                    route::<0>(c.hits, c.candidates);
                    c.add_to_totals();
                } else {
                    let c = gd_vectors::<6, _, _>(lookup, subject, n, table, test, &mut candidate);
                    route::<1>(c.hits, c.candidates);
                    c.add_to_totals();
                }
            }
            return;
        }
        let _ = whole;
        let mut counts = XDiagCounts::default();
        x_scan_cells_bf(lookup, subject, n, |s, hits| {
            let mut passed = 0;
            for &hit in hits {
                let q = hit.q();
                let e = table.entry(q, s);
                let (raw, pass) = gd_native(e.raw_bits(), s + offset, word, window);
                e.set_raw_bits(raw);
                if pass {
                    let last = e.last_hit() - offset;
                    candidate(q, s, last, s - last, e);
                    passed += 1;
                }
            }
            counts.add_cell(hits.len(), passed);
        });
        route::<2>(counts.hits, counts.candidates);
        counts.add_to_totals();
        return;
    }
    if selected() != 0 {
        route::<5>(0, 0);
    }
    x_scan_two_hit(
        lookup, subject, n, entries, mask, offset, window, word, candidate,
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
/// Safety: AVX2, coordinates in the ring, subject passes gd_fits().
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn update<const M: u8>(
    coords: [u32; 8],
    s: i32,
    table: &mut XDiagTable<'_>,
    t: XDiagTest,
) -> u32 {
    use std::arch::x86_64::*;
    let h = s + t.diag_offset;
    let e = |i: usize| table.entries.get_unchecked(coords[i] as usize).raw_bits() as i32;
    let old = _mm256_setr_epi32(e(0), e(1), e(2), e(3), e(4), e(5), e(6), e(7));
    let v = _mm256_set1_epi32(h);
    // M=4: remove the sign extension's right shift. The doubled
    // coordinate is still a signed i32. Only the movemask consumes the
    // candidate predicate, so the suppression bit is already in place.
    let flag = old;
    let x = _mm256_slli_epi32::<1>(old);
    let scale = 2;
    let keep = if M == 6 {
        // For native L, compare 2L > 2h - (flag ? 0 : 2W).
        let span = _mm256_andnot_si256(
            _mm256_srai_epi32::<31>(old),
            _mm256_set1_epi32(2 * t.window),
        );
        _mm256_cmpgt_epi32(x, _mm256_sub_epi32(_mm256_set1_epi32(2 * h), span))
    } else {
        _mm256_cmpgt_epi32(x, _mm256_set1_epi32(scale * (h - t.window)))
    };
    let overlap = _mm256_cmpgt_epi32(x, _mm256_set1_epi32(scale * (h - t.word_size)));
    let cand = _mm256_andnot_si256(_mm256_or_si256(flag, overlap), keep);
    let new = _mm256_castps_si256(_mm256_blendv_ps(
        _mm256_castsi256_ps(v),
        _mm256_castsi256_ps(old),
        _mm256_castsi256_ps(keep),
    ));
    let mut raw = [0u32; 8];
    _mm256_storeu_si256(raw.as_mut_ptr().cast(), new);
    for (c, r) in coords.into_iter().zip(raw) {
        table.entries.get_unchecked_mut(c as usize).set_raw_bits(r);
    }
    _mm256_movemask_ps(_mm256_castsi256_ps(cand)) as u32
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// Same safety and order as x_cell_avx2_defer_masked: distinct valid
// coordinates, a padded u16 lookup, and callbacks in ascending lane order.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
unsafe fn cell<const M: u8, H: XHit, F>(
    hits: &[H],
    s: i32,
    table: &mut XDiagTable<'_>,
    test: XDiagTest,
    candidate: &mut F,
    buffer: &mut Vec<i32>,
) -> u32
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    use std::arch::x86_64::*;
    let mut batches = hits.chunks_exact(X_DIAG_LANES);
    // Room for a full register past the last candidate (each batch stores eight lanes).
    buffer.clear();
    buffer.reserve(hits.len() + X_DIAG_LANES);
    let out = buffer.as_mut_ptr();
    let mut packed = 0usize;
    let mask = table.mask;
    for batch in &mut batches {
        let p = batch.as_ptr();
        // SAFETY: the batch has eight hits.
        let query = H::x_load8(p);
        // The coordinates from scalar loads of the hits, not taken out of `query`: the volatile
        // reads keep the compiler from extracting them from the register, which would start the
        // chain of the entry loads 3-6 cycles later (line R's probe of blastp's cell test,
        // 2026-10-18).
        // i < X_DIAG_LANES = batch.len()
        let lane_coords: [u32; X_DIAG_LANES] =
            std::array::from_fn(|i| (H::x_read_volatile(p.add(i)).wrapping_sub(s) & mask) as u32);
        debug_assert!(x_batch_coords_distinct(&lane_coords.map(|c| c as usize)));
        let lanes = update::<M>(lane_coords, s, table, test);

        let order = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
            X_PACK_LANES[lanes as usize].as_ptr().cast(),
        ));
        // packed <= the hits of the batches before this one, so the eight stores stay inside
        // the reserved capacity.
        _mm256_storeu_si256(
            out.add(packed).cast(),
            _mm256_permutevar8x32_epi32(query, order),
        );
        packed += lanes.count_ones() as usize;
    }
    let rest = batches.remainder();
    if !rest.is_empty() {
        let n = rest.len();
        let in_rest = _mm256_cmpgt_epi32(
            _mm256_set1_epi32(n as i32),
            _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
        );
        // Lanes 0..n hold the hits (the masked load reads nothing past them), the others the
        // first hit again: they read and store its entry as lane 0 does (x_batch_avx2_at).
        // SAFETY (`x_load_tail`): the lanes below `n` are set in `in_rest`; for `u16` hits the 16
        // bytes at `rest` lie inside the table's allocation (the cells and the overflow array
        // are padded, `XCell::PAD_CELLS` and `XCell::PAD_HITS`).
        let query = _mm256_blendv_epi8(
            _mm256_set1_epi32(rest[0].q()),
            H::x_load_tail(rest.as_ptr(), in_rest),
            in_rest,
        );
        let mut lane_hits = [0i32; X_DIAG_LANES];
        _mm256_storeu_si256(lane_hits.as_mut_ptr().cast(), query);
        let lane_coords: [u32; X_DIAG_LANES] =
            std::array::from_fn(|i| (lane_hits[i].wrapping_sub(s) & mask) as u32);
        debug_assert!(x_batch_coords_distinct(
            &lane_coords.map(|c| c as usize)[..n]
        ));
        // The repeated lanes' candidate bits are lane 0's; only lanes 0..n are hits.
        let lanes = update::<M>(lane_coords, s, table, test);
        {
            let lanes = lanes & ((1u32 << n) - 1);
            let order = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
                X_PACK_LANES[lanes as usize].as_ptr().cast(),
            ));
            // packed <= hits.len() - n, so the eight stores end inside the reserved capacity.
            _mm256_storeu_si256(
                out.add(packed).cast(),
                _mm256_permutevar8x32_epi32(query, order),
            );
            packed += lanes.count_ones() as usize;
        }
    }
    // The first `packed` values were stored above.
    buffer.set_len(packed);
    for &query_offset in buffer.iter() {
        let entry = table.entry(query_offset, s);
        // The batch stored a candidate's old value back, and no other batch of the cell touches
        // its entry, so this is the entry the test read.
        let last_hit = entry.last_hit().wrapping_sub(test.diag_offset);
        let diff = s.wrapping_sub(last_hit);
        candidate(query_offset, s, last_hit, diff, entry);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:596-606
        if M == 4 && entry.flag() != 0 {
            entry.set_last_hit(entry.last_hit() - test.window);
        }
    }
    packed as u32
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
unsafe fn gd_vectors<const M: u8, K: XCell, F>(
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    n: usize,
    table: &mut XDiagTable<'_>,
    test: XDiagTest,
    candidate: &mut F,
) -> XDiagCounts
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    let mut buffer = X_DEFER_BUFFER.take();
    let mut counts = XDiagCounts::default();
    x_scan_cells_bf(lookup, subject, n, |s, hits| {
        let passed = unsafe { cell::<M, _, _>(hits, s, table, test, candidate, &mut buffer) };
        counts.add_cell(hits.len(), passed);
    });
    X_DEFER_BUFFER.set(buffer);
    counts
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
#[cfg(test)]
#[test]
fn x_deadline_general_transitions() {
    for word in 2..=7 {
        for window in [word + 1, 16, 24, 40, 64, 255, 65536] {
            let end = (1 << 30) - 2 * window - 101;
            assert!(gd_fits(end, 100, word, window));
            assert!(!gd_fits(end + 1, 100, word, window));
            assert!(!gd_fits(end, usize::MAX, word, window));
            for offset in [window, end] {
                for s in 0..100 {
                    let h = s + offset;
                    for last in [
                        -window,
                        0,
                        h + 1,
                        h,
                        h - 1,
                        h - word + 1,
                        h - word,
                        h - word - 1,
                        h - window + 1,
                        h - window,
                        h - window - 1,
                    ] {
                        for f in 0..=1 {
                            let mut e = DiagStruct::default();
                            e.set_last_hit(last);
                            e.set_flag(f);
                            let native = gd_native(e.raw_bits(), h, word, window);
                            let mut biased = e;
                            if f != 0 {
                                biased.set_last_hit(last - window);
                            }
                            let (raw, pass) = gd_step(biased.raw_bits(), h, word, window);
                            biased.set_raw_bits(raw);
                            if biased.flag() != 0 {
                                biased.set_last_hit(biased.last_hit() + window);
                            }
                            let candidate = x_test_hit(&mut e, s, offset, window, word).is_some();
                            assert_eq!(native, (e.raw_bits(), candidate));
                            assert_eq!((biased, pass), (e, candidate));
                        }
                    }
                }
            }
        }
    }
    for (offset, word, window) in [(39, 3, 40), (40, 3, 0), (40, 4, 4), (40, 8, 40)] {
        assert!(!gd_fits(offset, 100, word, window));
    }
}
