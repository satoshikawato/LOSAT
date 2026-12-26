//! The diagonal table's entry of the protein word finders (NCBI's `DiagStruct`; TBLASTX, BLASTP,
//! BLASTX and the programs built on them) and the two-hit diagonal test of one hit on it
//! ([`x_test_hit`], generic over [`DiagCell`]), shared by BLASTP's scans and the one word of a
//! hard chunk shorter than the word (`common::hard_chunk_scan::OneWord`, BLASTP, BLASTX, TBLASTN
//! and TBLASTX); the entry of a hit's diagonal in a search's table ([`DiagTable`]: one ring,
//! [`DiagRing`], TBLASTN's `(last_hit, flag)` ring, or NCBI's ring of each query batch,
//! `common::query_batch_tables::QueryBatchTables`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-180

/// Diagonal structure for tracking hits (NCBI DiagStruct equivalent)
///
/// NCBI uses a bitfield: signed last_hit:31 + unsigned flag:1.
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct DiagStruct {
    /// Packed bitfield storage mirroring NCBI layout.
    /// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
    raw: u32,
}

impl Default for DiagStruct {
    /// NCBI: calloc zeros memory for initial allocation
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-180
    fn default() -> Self {
        Self { raw: 0 }
    }
}

impl DiagStruct {
    // Bitfield masks (last_hit: bits 0-30, flag: bit 31).
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
    const LAST_HIT_MASK: u32 = 0x7fff_ffff;
    const FLAG_MASK: u32 = 0x8000_0000;

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-60
    // No computation: it returns the packed (last_hit, flag) word of one cell so that the hit loops
    // and the shadow modes of other switches can read and compare diagonal tables cell by cell. It
    // does not change any value NCBI computes.
    /// The packed cell, for comparisons.
    #[inline]
    pub fn raw_bits(&self) -> u32 {
        self.raw
    }

    // No NCBI counterpart: it stores a packed (last_hit, flag) word that the caller computed with
    // the bit-field's rules (last_hit truncated to 31 bits, flag in bit 31), so that
    // LOSAT_X_BPDIAG's batched two-hit test (`blastp/x_seed_fused.rs`) writes an entry in one
    // store. It does not change any value NCBI computes.
    /// Store the packed cell.
    #[inline]
    pub fn set_raw_bits(&mut self, raw: u32) {
        self.raw = raw;
    }

    /// Return the flag (0/1).
    #[inline]
    pub fn flag(&self) -> u32 {
        (self.raw >> 31) & 1
    }

    /// Set the flag (0/1).
    #[inline]
    pub fn set_flag(&mut self, flag: u32) {
        let bit = (flag & 1) << 31;
        self.raw = (self.raw & Self::LAST_HIT_MASK) | bit;
    }

    /// Return last_hit as signed 31-bit value (sign-extended).
    #[inline]
    pub fn last_hit(&self) -> i32 {
        let raw = self.raw & Self::LAST_HIT_MASK;
        // Sign-extend 31-bit to 32-bit signed.
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
        ((raw << 1) as i32) >> 1
    }

    /// Set last_hit, truncating to 31-bit signed.
    #[inline]
    pub fn set_last_hit(&mut self, value: i32) {
        let masked = (value as u32) & Self::LAST_HIT_MASK;
        self.raw = (self.raw & Self::FLAG_MASK) | masked;
    }

    /// Clear diagonal state for a new scan
    ///
    /// NCBI s_BlastDiagClear
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:101-103
    #[inline]
    pub fn clear(window: i32) -> Self {
        let mut diag = Self::default();
        diag.set_flag(0);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:101-103
        diag.set_last_hit(window.wrapping_neg());
        diag
    }
}

/// A cell of a two-hit diagonal table ([`DiagStruct`], or TBLASTN's `(last_hit, flag)` cell)
/// exposing the four operations of NCBI's per-hit diagonal test ([`x_test_hit`],
/// `common::hard_chunk_scan::OneWord::test_on`).
pub(crate) trait DiagCell {
    /// Return the flag (0 or 1).
    fn flag(&self) -> u32;
    /// Set the flag (0 or 1).
    fn set_flag(&mut self, flag: u32);
    /// Return `last_hit`.
    fn last_hit(&self) -> i32;
    /// Set `last_hit`.
    fn set_last_hit(&mut self, value: i32);
}

impl DiagCell for DiagStruct {
    #[inline(always)]
    fn flag(&self) -> u32 {
        DiagStruct::flag(self)
    }

    #[inline(always)]
    fn set_flag(&mut self, flag: u32) {
        DiagStruct::set_flag(self, flag);
    }

    #[inline(always)]
    fn last_hit(&self) -> i32 {
        DiagStruct::last_hit(self)
    }

    #[inline(always)]
    fn set_last_hit(&mut self, value: i32) {
        DiagStruct::set_last_hit(self, value);
    }
}

impl DiagCell for (i32, bool) {
    #[inline(always)]
    fn flag(&self) -> u32 {
        u32::from(self.1)
    }

    #[inline(always)]
    fn set_flag(&mut self, flag: u32) {
        self.1 = (flag & 1) != 0;
    }

    #[inline(always)]
    fn last_hit(&self) -> i32 {
        self.0
    }

    #[inline(always)]
    fn set_last_hit(&mut self, last_hit: i32) {
        self.0 = last_hit;
    }
}

/// The diagonal test of one word hit as NCBI applies it before an extension, on the hit's own
/// entry. Returns `Some((last_hit, diff))` when the hit needs the rest of the test.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
//
// The sums and differences wrap (two's complement i32): that is what `+` and `-` do in release
// builds (no overflow checks), and what NCBI's arithmetic on its `subject_offset` (a `Uint4`) gives.
// LOSAT_X_BPDIAG's batches compute the same wrapping values per lane, and their tests compare
// with this function on offsets whose sum passes 2^31 - 1.
#[inline(always)]
pub(crate) fn x_test_hit<C: DiagCell>(
    entry: &mut C,
    subject_offset: i32,
    diag_offset: i32,
    window: i32,
    word_size: i32,
) -> Option<(i32, i32)> {
    if entry.flag() != 0 {
        let subject_plus_offset = subject_offset.wrapping_add(diag_offset);
        if subject_plus_offset >= entry.last_hit() {
            entry.set_last_hit(subject_plus_offset);
            entry.set_flag(0);
        }
        return None;
    }
    let last_hit = entry.last_hit().wrapping_sub(diag_offset);
    let diff = subject_offset.wrapping_sub(last_hit);
    if diff >= window {
        entry.set_last_hit(subject_offset.wrapping_add(diag_offset));
        return None;
    }
    if diff < word_size {
        return None;
    }
    Some((last_hit, diff))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:516-518, 776-779
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:46-65
// Each search of a query batch makes its own table, a ring of the power of two just at least the
// batch's concatenated length plus the window, and finds a hit's entry by the hit's diagonal in
// that batch's offsets: the query offset less the subject offset (two-hit), or the reverse
// (one-hit), masked by the ring's length.
/// The diagonal table of a word finder as a scan reads it: the entry of a hit's diagonal and the
/// first offset of the hit's query batch in the concatenated query, from which NCBI's search of
/// that batch counts its query offsets (the context test reads them,
/// `aa_ungapped.c:566-573`). One ring for the queries of one NCBI batch ([`DiagRing`], batch start
/// 0), TBLASTN's `(last_hit, flag)` ring, or NCBI's ring of each batch where a search holds
/// several (`common::query_batch_tables::QueryBatchTables`).
pub(crate) trait DiagTable {
    /// The cell stored in this table.
    type Cell: DiagCell;
    /// The entry of the two-hit hit at query offset `q` and subject offset `s`, and the first
    /// offset of its query batch.
    fn two_hit_entry(&mut self, q: i32, s: i32) -> (&mut Self::Cell, i32);
    /// The entry of the one-hit hit at query offset `q` and subject offset `s`.
    fn one_hit_entry(&mut self, q: i32, s: i32) -> &mut Self::Cell;
}

/// One ring of diagonal entries (`mask`: its length less one) whose queries are one NCBI query
/// batch from offset 0: the table of a search of one batch (BLASTX's unit, TBLASTX's frame loop,
/// BLASTP's call where the scan shares it).
pub(crate) struct DiagRing<'a> {
    pub(crate) entries: &'a mut [DiagStruct],
    pub(crate) mask: i32,
}

impl DiagTable for DiagRing<'_> {
    type Cell = DiagStruct;

    #[inline(always)]
    fn two_hit_entry(&mut self, q: i32, s: i32) -> (&mut DiagStruct, i32) {
        (
            &mut self.entries[(q.wrapping_sub(s) & self.mask) as usize],
            0,
        )
    }

    #[inline(always)]
    fn one_hit_entry(&mut self, q: i32, s: i32) -> &mut DiagStruct {
        &mut self.entries[(s.wrapping_sub(q) & self.mask) as usize]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-510, 566-573
// The scan's query offset is unsigned and counts from the start of the hit's query batch: the
// context test compares the offset less the distance with the context's first offset in unsigned
// arithmetic, so a distance past the batch's start passes it.
/// The distance `diff` of a two-hit hit at query offset `q` as the context test of a search of all
/// the queries reads it (`q - diff` in unsigned arithmetic below the context's first offset: a new
/// hit), so that the test gives the result of NCBI's search of the hit's query batch, which
/// starts at `batch_start`: where `q - diff` falls at or after 0 and before the batch's start,
/// NCBI's offset less the distance lies below 0 and passes the test, so the distance becomes one
/// past the query offset (the offset less it lies below 0 too). Every other distance is the same in
/// both (a context lies at or after the start of its batch).
#[inline(always)]
pub(crate) fn batch_context_distance(q: i32, diff: i32, batch_start: i32) -> i32 {
    if (q.wrapping_sub(diff) as u32) < batch_start as u32 {
        q.wrapping_add(1)
    } else {
        diff
    }
}

// No NCBI counterpart. Keep the experiment off unless explicitly requested.
#[inline]
pub(crate) fn gd_enabled() -> bool {
    static MODE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| matches!(std::env::var("LOSAT_X_DEADLINE").as_deref(), Ok("gd" | "gr")))
}

// No NCBI counterpart. Selective experiment: only BLASTP and the
// BLASTX fused scan. No implicit query splitting or threshold changes.
#[inline]
pub(crate) fn gd_amino() -> bool {
    static MODE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| gd_enabled() || std::env::var("LOSAT_X_DEADLINE").as_deref()==Ok("ga"))
}

// No NCBI counterpart. Refined scheduling on the translated scans.
#[inline]
pub(crate) fn gd_refined() -> bool {
    static MODE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| std::env::var("LOSAT_X_DEADLINE").as_deref() == Ok("gr"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// Under gd_fits, 0 <= h - W < h - w < 2^30. The unsigned interval
// [h-W+1, h-w] cannot contain a flagged or negative stored word.
// Its width is W-w. Thus candidate detection needs no flag extraction.
// Doubling discards bit 31 and restores signed order for the keep test.
#[inline(always)]
pub(crate) fn gd_fast(raw:u32, h:i32, w:i32, window:i32) -> (u32,bool) {
    let candidate = ((h-w) as u32).wrapping_sub(raw) < (window-w) as u32;
    let keep = ((raw<<1) as i32) > 2*(h-window);
    (if keep {raw} else {h as u32}, candidate)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// A mixed ring keeps the original encoding for flagged entries.
#[inline(always)]
pub(crate) fn gd_fast_native(raw:u32, h:i32, w:i32, window:i32) -> (u32,bool) {
    let candidate = ((h-w) as u32).wrapping_sub(raw) < (window-w) as u32;
    let limit=if raw>>31==0 { h-window } else { h };
    let keep=((raw<<1) as i32) > 2*limit;
    (if keep {raw} else {h as u32}, candidate)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
// Require a positive two-hit window, a valid word and headroom in the
// signed 31-bit field even after an extension. Check the entire walk.
#[inline]
pub(crate) fn gd_fits(offset: i32, n: usize, word: i32, window: i32) -> bool {
    (2..=7).contains(&word) && window > word && offset >= window &&
        n >= word as usize && n < (1usize << 30) &&
        i64::from(offset) + n as i64 + 2 * i64::from(window) < (1i64 << 30)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// BIASED: stored coordinate T-W. NATIVE: represent the same predicate by
// shifting the comparison threshold for a suppressed hit. This version can
// share a live ring with unmodified walkers. A candidate is always native.
#[inline(always)]
fn gd_transition<const BIASED: bool>(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    let last = ((raw << 1) as i32) >> 1;
    let flag_mask = (raw as i32) >> 31;
    let limit = if BIASED { h - window } else { h - (window & !flag_mask) };
    let keep = last > limit;
    let candidate = keep & (last <= h - word) & (flag_mask == 0);
    (if keep { raw } else { h as u32 }, candidate)
}

#[inline(always)]
pub(crate) fn gd_step(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    gd_transition::<true>(raw, h, word, window)
}

#[inline(always)]
pub(crate) fn gd_native(raw: u32, h: i32, word: i32, window: i32) -> (u32, bool) {
    gd_transition::<false>(raw, h, word, window)
}

// No NCBI counterpart. Only diagnostic builds count completed scans or
// blocks. No per-hit atomics in the timed CLI.
#[cfg(feature = "deadmetrics")]
static GD: [[std::sync::atomic::AtomicU64; 3]; 16] =
    [const { [const { std::sync::atomic::AtomicU64::new(0) }; 3] }; 16];

#[cfg(feature = "deadmetrics")]
pub(crate) fn gd_record(route: usize, hits: u64, candidates: u64) {
    for (slot, n) in GD[route].iter().zip([1, hits, candidates]) {
        slot.fetch_add(n, std::sync::atomic::Ordering::Relaxed);
    }
}

#[cfg(feature = "deadmetrics")]
pub(crate) fn gd_print() {
    if !gd_amino() { return; }
    for (i, row) in GD.iter().enumerate() {
        let [calls, hits, candidates] =
            std::array::from_fn(|k| row[k].load(std::sync::atomic::Ordering::Relaxed));
        if calls != 0 {
            eprintln!("[GD] route={i} calls={calls} hits={hits} candidates={candidates}");
        }
    }
}

#[cfg(test)]
#[test]
fn x_deadline_general_transitions() {
    for word in 2..=7 {
        for window in [word + 1, 16, 24, 40, 64, 255, 65536] {
            let end = (1 << 30) - 2*window - 101;
            assert!(gd_fits(end, 100, word, window));
            assert!(!gd_fits(end + 1, 100, word, window));
            assert!(!gd_fits(end, usize::MAX, word, window));
            for offset in [window, end] {
                for s in 0..100 {
                    let h = s + offset;
                    for last in [-window, 0, h+1, h, h-1, h-word+1, h-word, h-word-1,
                                 h-window+1, h-window, h-window-1] {
                        for f in 0..=1 {
                            let mut e = DiagStruct::default();
                            e.set_last_hit(last);
                            e.set_flag(f);
                            let native = gd_native(e.raw_bits(), h, word, window);
                            assert_eq!(native,gd_fast_native(e.raw_bits(),h,word,window));
                            let mut biased = e;
                            if f != 0 { biased.set_last_hit(last-window); }
                            let (raw, pass) = gd_step(biased.raw_bits(), h, word, window);
                            assert_eq!((raw, pass),gd_fast(biased.raw_bits(),h,word,window));
                            biased.set_raw_bits(raw);
                            if biased.flag() != 0 { biased.set_last_hit(biased.last_hit()+window); }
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
