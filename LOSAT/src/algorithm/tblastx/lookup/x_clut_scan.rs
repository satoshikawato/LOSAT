//! EXPERIMENT (LOSAT_X_CLUTBLOCK; class platform): the scan of the flat compressed tables of word
//! sizes 5 to 7 (`-task tblastn-fast`, `-task blastx-fast`, `-word_size` 5 to 7 of tblastn and
//! blastx) by blocks, [`XFlatCompressedLookup::x_scan_by_blocks`]: the arguments of
//! `XFlatCompressedLookup::scan_subject`, the same pairs in the same order, the same return value
//! and the same `s_range` on every call, so both callers (tblastn's `x_scan_compressed_call`,
//! blastx's `x_compressed_scan`) and every consumer of the pairs stay as they are. It runs on
//! x86-64 CPUs with AVX2 and POPCNT, on little-endian aarch64 (NEON) and on wasm32 with simd128;
//! `LOSAT_X_CLUTBLOCK=0` and other CPUs run `scan_subject` (a CPU choice between forms of one list,
//! as `LOSAT_X_LISTSTEP`'s).
//! blastp-fast's scans of the same tables do not call it. With `LOSAT_X_STATS` set, `main` prints
//! `[X_STATS] CLUTBLOCK calls= by_blocks=` at exit (`x_clutblock_print_summary`).
//!
//! The block lister. A range's word starts are cut into blocks of `X_SCAN_BLOCK` starts. For a
//! block it lists, in order, each start whose word's letters are all in the compressed alphabet
//! and whose index has its presence bit, with the index and the subject offset, eight starts a
//! step with AVX2 and sixteen with NEON and simd128 (`x_list_avx2`, `x_list_neon`, `x_list_wasm` of
//! `x_clut_scan_blocks.rs`); then it copies each listed cell's hits with `scan_subject`'s copy
//! (`x_copy_cell`): a cell of `numhits` hits is copied whole when
//! `numhits <= array_size - totalhits`, else the call stops with `s_range[1]` at that start, and
//! the next call lists again from there (at most one block listed twice).
//!
//! Byte identity. NCBI's scan (blast_aascan.c:264-409) tests a start's presence bit only when its
//! word's `W` letters are all in the alphabet: a letter outside it sets the preshift to 0 and steps
//! over the `W - 1` next starts while it rolls the index in again (`skip`), and a letter outside it
//! met there restarts that count; so the starts it tests are those whose `W` letters are all in the
//! alphabet, in order, and the index it tests is the sum of the word's digits, each times the
//! alphabet's size `A` to the power of its place (the first letter's place 0): the reciprocal
//! divisions are exact below `A^W` (lib test
//! `the_scan_divisions_are_exact_below_the_indexes_of_each_word_length`: 15 letters below 15^6,
//! 10 below 10^7). Its letters past the subject are read as NULLB (`scan_subject` reads them as
//! 0), as here. The listing forms that sum for the starts of a step at once from a table of digits made
//! from the table's scaled letters, and lists the starts NCBI's scan tests with their indexes (lib
//! test `the_listing_equals_the_starts_ncbi_tests`); the copy is `scan_subject`'s: the same cells
//! in the same order, the same stop, the same `s_range[1]` (lib test
//! `the_block_scan_equals_scan_subject_on_every_call`).
//!
//! Where the table's letters do not give digits the listing can use (`XScanTable::covers`,
//! `x_scan_digits`; no table of BLOSUM62 or another matrix's compressed alphabets fails them)
//! the call runs `scan_subject`.

use super::*;

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little"),
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[path = "x_clut_scan_blocks.rs"]
pub(in crate::algorithm::tblastx) mod blocks;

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
/// is on and the CPU has the vector forms; none with `LOSAT_X_CLUTBLOCK=0`).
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
    /// switch is on and the CPU has the vector forms, else `scan_subject`: the same pairs, return
    /// value and `s_range` on every call. `CALLER` gives each caller a copy of `scan_subject` of
    /// its own (`X_TBLASTN`, `X_BLASTX`).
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
            all(target_arch = "aarch64", target_endian = "little"),
            all(target_arch = "wasm32", target_feature = "simd128")
        ))]
        if blocks::x_block_scan_on() {
            // SAFETY: x_block_scan_on is true only where the CPU has the vector forms.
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
