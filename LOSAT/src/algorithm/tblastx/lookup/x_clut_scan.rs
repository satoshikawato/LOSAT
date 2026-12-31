//! EXPERIMENT (LOSAT_X_CLUTBLOCK; class platform): the scan of the flat compressed tables of word
//! sizes 5 to 7 (`-task tblastn-fast`, `-task blastx-fast`, `-word_size` 5 to 7 of tblastn and
//! blastx) by blocks, [`XFlatCompressedLookup::x_scan_by_blocks`]: the arguments of
//! `XFlatCompressedLookup::scan_subject`, the same pairs in the same order, the same return value
//! and the same `s_range` on every call, so both callers (tblastn's `x_scan_compressed_call`,
//! blastx's `x_compressed_scan`) and every consumer of the pairs stay as they are. The block scan
//! (`x_clut_blocks.rs`) runs on x86-64 CPUs with AVX2 and POPCNT and on wasm32 with simd128 (every
//! build of this repository); `LOSAT_X_CLUTBLOCK=0`, other CPUs and aarch64 run `scan_subject` (a
//! CPU choice between two forms of one list, as `LOSAT_X_LISTSTEP`'s). blastp-fast's scans of the
//! same tables do not call it. With `LOSAT_X_STATS` set, `main` prints
//! `[X_STATS] CLUTBLOCK calls= by_blocks=` at exit (`x_clutblock_print_summary`).

use super::*;

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[path = "x_clut_blocks.rs"]
pub(crate) mod blocks;

// No NCBI counterpart: LOSAT_X_STATS counters; they do not change any value NCBI computes.
/// The calls of [`XFlatCompressedLookup::x_scan_by_blocks`] (`[0]`, `calls=`) and those of them
/// that ran by blocks (`[1]`, `by_blocks=`), counted once per call with `LOSAT_X_STATS`.
static X_CALLS: [AtomicU64; 2] = [const { AtomicU64::new(0) }; 2];

// No NCBI counterpart: counts for LOSAT_X_STATS; it does not change any value NCBI computes.
/// Counts a call of `x_scan_by_blocks`, `by_blocks` where it ran by blocks, with `LOSAT_X_STATS`.
#[inline(always)]
fn x_count_call(by_blocks: bool) {
    if crate::utils::xstats::on() {
        X_CALLS[0].fetch_add(1, Ordering::Relaxed);
        X_CALLS[1].fetch_add(u64::from(by_blocks), Ordering::Relaxed);
    }
}

/// EXPERIMENT (LOSAT_X_CLUTBLOCK): the `[X_STATS] CLUTBLOCK calls= by_blocks=` line (printed by
/// `main` at exit) with `LOSAT_X_STATS`, when tblastn or blastx scanned a flat compressed table:
/// the scan calls of those tables, and the calls that ran by blocks (all of them where the switch
/// is on and the target or CPU has the block scan; none with `LOSAT_X_CLUTBLOCK=0`).
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub(crate) fn x_clutblock_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let [calls, by_blocks] = X_CALLS.each_ref().map(|c| c.load(Ordering::Relaxed));
        if calls > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] CLUTBLOCK calls={calls} by_blocks={by_blocks}"
            );
        }
    }
}

impl<H: XQueryOffset> XFlatCompressedLookup<H> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    /// EXPERIMENT (LOSAT_X_CLUTBLOCK): [`Self::scan_subject`] by blocks (module text) where the
    /// switch is on and the target or CPU has the block scan, else `scan_subject`: the same pairs,
    /// return value and `s_range` on every call. `CALLER` gives each caller a copy of
    /// `scan_subject` of its own (`X_TBLASTN`, `X_BLASTX`).
    #[inline(always)]
    pub(crate) fn x_scan_by_blocks<const CALLER: u8>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> i32 {
        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "wasm32", target_feature = "simd128")
        ))]
        if blocks::x_block_scan_on() {
            // SAFETY: x_block_scan_on is true only where `x_block_scan_cpu` is.
            let scanned = unsafe {
                self.x_scan_blocks(subject, seq_ranges, offset_pairs, array_size, s_range)
            };
            if let Some(totalhits) = scanned {
                x_count_call(true);
                return totalhits;
            }
        }
        x_count_call(false);
        self.scan_subject::<CALLER>(subject, seq_ranges, offset_pairs, array_size, s_range)
    }
}
