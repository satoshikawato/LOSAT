//! DUST filter implementation for masking low-complexity regions in nucleotide sequences.
//!
//! This implements the symmetric DUST algorithm as described in NCBI BLAST.
//! The algorithm identifies low-complexity regions by calculating triplet-based
//! complexity scores within sliding windows.
//!
//! NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp, c++/include/algo/dustmask/symdust.hpp

use std::collections::VecDeque;

use crate::utils::random_gen::NcbiRandom;

/// DUST filter parameters
#[derive(Debug, Clone)]
pub struct DustParams {
    /// Score threshold (default: 20, valid range: 2-64)
    pub level: u32,
    /// Maximum window size (default: 64, valid range: 8-64)
    pub window: usize,
    /// Maximum distance to merge consecutive masked intervals (default: 1, valid range: 1-32)
    pub linker: usize,
}

impl Default for DustParams {
    fn default() -> Self {
        Self {
            level: 20,
            window: 64,
            linker: 1,
        }
    }
}

impl DustParams {
    pub fn new(level: u32, window: usize, linker: usize) -> Self {
        // Validate and clamp parameters to NCBI BLAST ranges
        let level = if (2..=64).contains(&level) { level } else { 20 };
        let window = if (8..=64).contains(&window) {
            window
        } else {
            64
        };
        let linker = if (1..=32).contains(&linker) {
            linker
        } else {
            1
        };
        Self {
            level,
            window,
            linker,
        }
    }
}

/// Represents a masked interval in a sequence (0-based, inclusive start, exclusive end)
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MaskedInterval {
    pub start: usize,
    pub end: usize,
}

impl MaskedInterval {
    pub fn new(start: usize, end: usize) -> Self {
        Self { start, end }
    }
}

/// Perfect interval - represents a region that exceeds the complexity threshold
#[derive(Debug, Clone, Copy)]
struct PerfectInterval {
    start: usize,
    end: usize,
    score: u32,
    len: usize,
}

impl PerfectInterval {
    fn new(start: usize, end: usize, score: u32, len: usize) -> Self {
        Self {
            start,
            end,
            score,
            len,
        }
    }
}

/// DUST masker implementation following NCBI BLAST's symmetric DUST algorithm
pub struct DustMasker {
    window: usize,
    linker: usize,
    low_k: u8,
    thresholds: Vec<u32>,
}

impl DustMasker {
    /// Create a new DUST masker with the given parameters
    pub fn new(level: u32, window: usize, linker: usize) -> Self {
        let params = DustParams::new(level, window, linker);

        // low_k: max triplet multiplicity that guarantees window score is not above threshold
        let low_k = (params.level / 5) as u8;

        // Build threshold table: thresholds[i] = i * level for i in 1..window-2
        // thresholds[0] = 1 (special case)
        let mut thresholds = Vec::with_capacity(params.window - 2);
        thresholds.push(1);
        for i in 1..(params.window - 2) {
            thresholds.push(i as u32 * params.level);
        }

        Self {
            window: params.window,
            linker: params.linker,
            low_k,
            thresholds,
        }
    }

    /// Create a DUST masker with default parameters
    #[cfg(test)]
    pub fn with_defaults() -> Self {
        Self::new(20, 64, 1)
    }

    /// `CSymDustMasker::operator()` of `seq`: the masked intervals of the whole sequence, with a
    /// new masker's random numbers (blastn's `Blast_FindDustFilterLoc` makes one masker per query).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:286-290
    pub fn mask_sequence(&self, seq: &[u8]) -> Vec<MaskedInterval> {
        if seq.is_empty() {
            return Vec::new();
        }
        self.mask_range(seq, 0, seq.len() - 1, &mut NcbiRandom::default())
    }

    /// `CSymDustMasker::operator()` of `seq`, `start` and `stop`: the masked intervals of the
    /// positions `start..=stop` (NCBI's `stop` is the last position), drawing the random numbers of
    /// `N` from `rng`, the masker's converter (dustmasker calls one masker over the pieces of a
    /// sequence between runs of `N`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:214-229
    /// The port of this function step by step is `mask_range_reference` in `dust_tests.rs`, which
    /// the tests compare with the form here (`x_dust_regs.rs`). It needs a window of at most
    /// `X_RING` (64, the largest NCBI window), which `DustParams::new` ensures.
    ///
    /// Inlined into each caller with `x_mask_range_regs`, so blastn's `mask_sequence` gets a copy
    /// with `start` 0, `stop` the last position and its own random state. One shared copy for
    /// blastn and dustmasker kept those values live in the inner loop, which then moved
    /// registers on every letter: blastn's DUST ran 7.6 % more instructions than dev's
    /// (callgrind of ba17fdf17, megablast, 12 MB of cDNA). That was before the letters of a full
    /// window had a function of their own (`x_run_full`), which all callers share.
    #[inline(always)]
    pub(crate) fn mask_range(
        &self,
        seq: &[u8],
        start: usize,
        stop: usize,
        rng: &mut NcbiRandom,
    ) -> Vec<MaskedInterval> {
        if seq.is_empty() {
            return Vec::new();
        }
        let stop = stop.min(seq.len() - 1);
        let start = start.min(stop);
        debug_assert!(self.window <= X_RING);
        self.x_mask_range_regs(seq, start, stop, rng)
    }

    /// Save masked regions from perfect intervals
    ///
    /// Not inlined: most letters save nothing, and its state would take the registers of the loops
    /// that call it.
    #[inline(never)]
    fn save_masked_regions(
        &self,
        result: &mut Vec<MaskedInterval>,
        wstart: usize,
        offset: usize,
        perfect_list: &mut VecDeque<PerfectInterval>,
    ) {
        if perfect_list.is_empty() {
            return;
        }

        // Get the last (oldest) perfect interval
        if let Some(p) = perfect_list.back() {
            if p.start < wstart {
                let interval_start = p.start + offset;
                // NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:185-208
                // NCBI stores b1.second as an inclusive CSeq_loc endpoint
                // (dust_filter.cpp:101-112 passes GetTo() through). LOSAT's
                // `MaskedInterval` is 0-based half-open, so add one here.
                let interval_end = p.end + offset + 1;

                // Try to merge with previous interval if within linker distance
                if let Some(last) = result.last_mut() {
                    if last.end.saturating_sub(1) + self.linker >= interval_start {
                        last.end = last.end.max(interval_end);
                    } else {
                        result.push(MaskedInterval::new(interval_start, interval_end));
                    }
                } else {
                    result.push(MaskedInterval::new(interval_start, interval_end));
                }

                // Remove processed perfect intervals
                while let Some(p) = perfect_list.back() {
                    if p.start < wstart {
                        perfect_list.pop_back();
                    } else {
                        break;
                    }
                }
            }
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/dustmask/symdust.cpp:43,173
/// NCBI accepts windows up to 64, so a window holds at most 62 triplets. 64 slots with
/// index arithmetic modulo 64 are enough.
/// Capacity of the ring buffer (the largest DUST window).
const X_RING: usize = 64;

/// NCBI reference (598d8ae6): c++/include/algo/dustmask/symdust.hpp:75-84
/// The same mapping as `convert_iupac_to_ncbi2na` (`dust_tests.rs`) in a 256-entry table (it also lists the
/// lower case letters and `U` that function accepts). Entry 4 means that the caller
/// draws a random number, as NCBI does for `N`.
/// `convert_iupac_to_ncbi2na` as a table; 4 = draws a random number.
static X_BASE_CODE: [u8; 256] = {
    let mut t = [0u8; 256];
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t[b'U' as usize] = 3;
    t[b'u' as usize] = 3;
    t[b'N' as usize] = 4;
    t[b'n' as usize] = 4;
    t
};

#[path = "x_dust_regs.rs"]
mod x_dust_regs;

#[cfg(test)]
#[path = "dust_tests.rs"]
mod tests;
