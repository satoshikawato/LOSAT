//! Experimental BLASTP dispatch. LOSAT_BP_CROSS is deliberately opt-in and local to
//! this prototype. No change to the index, word selection or extension callback.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-605

use super::*;
use crate::algorithm::blastp::args::BlastpApp;

#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mode {
    Direct,
    Deferred,
    Small,
}

// No NCBI counterpart: an explicit selection for measurements only.
#[cfg(target_arch = "x86_64")]
fn requested() -> Option<Mode> {
    static VALUE: std::sync::OnceLock<Option<Mode>> = std::sync::OnceLock::new();
    *VALUE.get_or_init(|| match std::env::var("LOSAT_BP_CROSS").as_deref() {
        Ok("direct") => Some(Mode::Direct),
        Ok("defer") => Some(Mode::Deferred),
        Ok("small") => Some(Mode::Small),
        _ => None,
    })
}

// No NCBI counterpart: the cross-cell representation must recover every query offset.
// The same bounds are asserted by x_cross_check_bounds. Test before dispatch so a
// table outside that representation continues to use the original scan.
#[cfg(target_arch = "x86_64")]
pub(super) fn fits(length: i32, mask: i32) -> bool {
    let size = i64::from(mask) + 1;
    size > 0 && (size & (size - 1)) == 0 && (0..=size).contains(&i64::from(length))
}

// No NCBI counterpart: count scans, hits and split windows separately from BPDIAG.
#[cfg(target_arch = "x86_64")]
static TOTALS: [std::sync::atomic::AtomicU64; 5] =
    [const { std::sync::atomic::AtomicU64::new(0) }; 5];

#[cfg(target_arch = "x86_64")]
pub(super) fn timing() {
    if let Some(mode) = requested() {
        let [scans, cells, hits, candidates, splits] = TOTALS
            .each_ref()
            .map(|v| v.swap(0, std::sync::atomic::Ordering::Relaxed));
        crate::report::ostream::diag_line!(
            "[TIMING] bp_cross: mode={mode:?} scans={scans} cells={cells} hits={hits} candidates={candidates} splits={splits}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-605
// Only BLASTP's standard two-hit tables. PSI-BLAST round one also uses the caller.
// Respect the scalar, 128-bit and non-default diagnostic overrides.
#[allow(clippy::too_many_arguments)]
pub(crate) fn scan<K: XCell, F>(
    app: BlastpApp,
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    subject_length: usize,
    diag_array: &mut [DiagStruct],
    diag_mask: i32,
    diag_offset: i32,
    window: i32,
    word_size: i32,
    candidate: F,
) where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    #[cfg(target_arch = "x86_64")]
    if let Some(mode) = requested() {
        if app == BlastpApp::Blastp
            && window > 0
            && x_diag_mode() == XDiagMode::Avx2DeferMasked
            && x_cross_available()
            && fits(lookup.query_length, diag_mask)
        {
            let mut table = XDiagTable::new(diag_array, diag_mask);
            let test = XDiagTest {
                diag_offset,
                window,
                word_size,
                prefetch: X_PREFETCH_DISTANCE,
            };
            let mut candidate = candidate;
            let counts = run(
                mode,
                lookup,
                subject,
                subject_length,
                &mut table,
                test,
                &mut candidate,
            );
            // No NCBI counterpart: without diagnostics, pay exactly the ordinary
            // scan's three totals for a non-empty scan. Only collect the
            // additional cross-cell counters during a separate diagnostic run.
            static TIMING: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
            if !*TIMING.get_or_init(|| std::env::var_os("LOSAT_TIMING").is_some()) {
                counts.diag.add_to_totals();
                return;
            }
            let XDiagCounts {
                cells,
                hits,
                candidates,
            } = counts.diag;
            for (total, n) in TOTALS
                .iter()
                .zip([1, cells, hits, candidates, counts.splits])
            {
                total.fetch_add(n, std::sync::atomic::Ordering::Relaxed);
            }
            return;
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    let _ = app;
    x_scan_two_hit(
        lookup,
        subject,
        subject_length,
        diag_array,
        diag_mask,
        diag_offset,
        window,
        word_size,
        candidate,
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:508-605
// The original cross-cell conflict handling and flush order apply to all three arms.
#[cfg(target_arch = "x86_64")]
pub(super) fn run<K: XCell, F>(
    mode: Mode,
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    subject_length: usize,
    table: &mut XDiagTable<'_>,
    test: XDiagTest,
    candidate: &mut F,
) -> XCrossCounts
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    if mode != Mode::Small {
        return x_scan_cells_cross::<X_CROSS_CHUNK, K, F>(
            true,
            mode == Mode::Deferred,
            lookup,
            subject,
            subject_length,
            table,
            test,
            candidate,
        );
    }
    assert!(x_cross_available());
    x_cross_check_bounds(lookup.query_length, table.mask);
    // SAFETY: feature and offset checks above. The lookup owns padded lists for u16.
    unsafe { small(lookup, subject, subject_length, table, test, candidate) }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-516
// Use one vector per piece instead of three for short cells. The hit order is the
// same and the existing drain resolves repeated coordinates before any dependent load.
// Safety: AVX2 and POPCNT, lookup offsets recoverable with table.mask, as in run.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
unsafe fn small<K: XCell, F>(
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    subject_length: usize,
    table: &mut XDiagTable<'_>,
    test: XDiagTest,
    candidate: &mut F,
) -> XCrossCounts
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    use std::arch::x86_64::*;
    let mut stage = X_CROSS_STAGE.take();
    let cross = XCross::<X_CROSS_CHUNK>::new::<true>(&mut stage);
    let mut counts = XCrossCounts::default();
    let mut staged = 0usize;
    let lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let mask = _mm256_set1_epi32(table.mask);
    x_scan_cells_bf(lookup, subject, subject_length, |s, hits| {
        counts.diag.add_staged(hits.len());
        let pos = _mm256_set1_epi32(s);
        for part in hits.chunks(X_DIAG_LANES) {
            debug_assert!(part.iter().all(|q| (0..=table.mask).contains(&q.q())));
            // SAFETY: a full part contains eight hits. A tail has 1..7, masked
            // for i32 and padded for u16 by the same contract as x_cross_cell.
            // staged < CHUNK and each array has at least eight spare slots.
            // Only the real lanes advance staged, so padding is never consumed.
            unsafe {
                let q = if part.len() == X_DIAG_LANES {
                    K::Hit::x_load8(part.as_ptr())
                } else {
                    K::Hit::x_load_tail(
                        part.as_ptr(),
                        _mm256_cmpgt_epi32(_mm256_set1_epi32(part.len() as i32), lanes),
                    )
                };
                let coord = _mm256_and_si256(_mm256_sub_epi32(q, pos), mask);
                _mm256_storeu_si256(cross.coord().add(staged).cast(), coord);
                _mm256_storeu_si256(cross.subject().add(staged).cast(), pos);
                staged += part.len();
                if staged >= X_CROSS_CHUNK {
                    staged = x_cross_drain::<true, X_CROSS_CHUNK, F>(
                        cross,
                        staged,
                        false,
                        table,
                        test,
                        candidate,
                        &mut counts,
                    );
                }
            }
        }
    });
    // SAFETY: staged < CHUNK, all stored coordinates satisfy the checked mask,
    // and the stage includes the deferred records. Flush even a partial batch.
    unsafe {
        x_cross_drain::<true, X_CROSS_CHUNK, F>(
            cross,
            staged,
            true,
            table,
            test,
            candidate,
            &mut counts,
        );
    }
    X_CROSS_STAGE.set(stage);
    counts
}
