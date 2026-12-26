//! Optional standard BLASTP dispatch to the existing BLASTX deferred AVX2 kernel.
//! No change to the word selection, order of hits, or extension callback.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-605

use super::*;
use crate::algorithm::blastp::args::BlastpApp;

#[cfg(target_arch = "x86_64")]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mode {
    Off,
    Auto,
    Deferred,
}

#[cfg(target_arch = "x86_64")]
struct Config {
    mode: Mode,
    limit: u64,
    report: bool,
}

// No NCBI counterpart: the switches control LOSAT's implementation only.
#[cfg(target_arch = "x86_64")]
fn config() -> &'static Config {
    static VALUE: std::sync::OnceLock<Config> = std::sync::OnceLock::new();
    VALUE.get_or_init(|| Config {
        mode: match std::env::var("LOSAT_BP_CROSS").as_deref() {
            Ok("auto") => Mode::Auto,
            Ok("defer") => Mode::Deferred,
            _ => Mode::Off,
        },
        // Hundredths of a hit per nonempty lookup cell, as in x_bp_table_ratio.
        limit: std::env::var("LOSAT_BP_CROSS_MAX")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(2000),
        report: std::env::var("LOSAT_BP_REPORT").as_deref() == Ok("1"),
    })
}

// No NCBI counterpart: dense cells already occupy most lanes in the existing path.
// The provisional limit is tunable; neither branch filters hits or candidates.
#[cfg(target_arch = "x86_64")]
pub(super) fn choose(mode: Mode, ratio: u64, limit: u64) -> bool {
    match mode {
        Mode::Off => false,
        Mode::Auto => ratio > 0 && ratio <= limit,
        Mode::Deferred => true,
    }
}

// No NCBI counterpart: the same conditions as x_cross_check_bounds. A table
// outside the cross-cell representation continues to use the original scan.
#[cfg(target_arch = "x86_64")]
pub(super) fn fits(length: i32, mask: i32) -> bool {
    let size = i64::from(mask) + 1;
    size > 0 && (size & (size - 1)) == 0 && (0..=size).contains(&i64::from(length))
}

// No NCBI counterpart: diagnostic-only per-path milestones. No shared atomic
// update on timed runs. Counts are subject scans, not the number of DB passes.
#[cfg(target_arch = "x86_64")]
#[cold]
fn record(cross: bool, ratio: u64, limit: u64) {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    static SCANS: [AtomicU64; 2] = [AtomicU64::new(0), AtomicU64::new(0)];
    let scans = SCANS[usize::from(cross)].fetch_add(1, Relaxed) + 1;
    if scans.is_power_of_two() {
        let path = if cross { "defer" } else { "native" };
        eprintln!("[BP_CROSS] path={path} scans={scans} ratio100={ratio} limit100={limit}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-605
// Only BLASTP's standard two-hit tables. Respect scalar, 128-bit and other
// diagnostic overrides. PSI-BLAST round one also uses the caller.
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
    let cfg = config();
    #[cfg(target_arch = "x86_64")]
    let mut density = 0;
    #[cfg(target_arch = "x86_64")]
    if (cfg.mode != Mode::Off || cfg.report)
        && app == BlastpApp::Blastp
        && window > 0
        && x_diag_mode() == XDiagMode::Avx2DeferMasked
        && x_cross_available()
        && fits(lookup.query_length, diag_mask)
    {
        // Cached per worker/table by the existing BLASTP dispatcher. Collisions
        // affect the implementation choice only, never the numerical results.
        density = x_bp_table_ratio(lookup).0;
        if choose(cfg.mode, density, cfg.limit) {
            let mut table = XDiagTable::new(diag_array, diag_mask);
            let test = XDiagTest {
                diag_offset,
                window,
                word_size,
                prefetch: X_PREFETCH_DISTANCE,
            };
            let mut candidate = candidate;
            let counts = run(
                lookup,
                subject,
                subject_length,
                &mut table,
                test,
                &mut candidate,
            );
            counts.diag.add_to_totals();
            if cfg.report {
                record(true, density, cfg.limit);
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
    #[cfg(target_arch = "x86_64")]
    if cfg.report {
        record(false, density, cfg.limit);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:508-605
// The existing checked wrapper enforces CPU and coordinate preconditions.
// Use the original conflict handling and flush order for deferred extensions.
#[cfg(target_arch = "x86_64")]
pub(super) fn run<K: XCell, F>(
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
    x_scan_cells_cross::<X_CROSS_CHUNK, K, F>(
        true,
        true,
        lookup,
        subject,
        subject_length,
        table,
        test,
        candidate,
    )
}
