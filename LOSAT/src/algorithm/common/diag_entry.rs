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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-510,566-573
/// Check the first hit in the query batch's unsigned coordinates. Underflow
/// wraps, including the case of a previous hit in an earlier hard chunk.
/// A single PSSM with its own signed offset check does not use this guard.
#[inline(always)]
pub(crate) fn crosses_context(q: u32, diff: i32, start: u32) -> bool {
    q.wrapping_sub(diff as u32) < start
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-606
/// Subject coordinates of one two-hit decision. The caller supplies the
/// context, the extension and the cell representation. In particular, a
/// frame's compact table need not acquire a second, unpacked table.
#[derive(Clone, Copy)]
pub(crate) struct TwoHit {
    s: i32,
    offset: i32,
    word: i32,
}

impl TwoHit {
    #[inline(always)]
    pub(crate) fn new(s: i32, offset: i32, word: i32) -> Self {
        Self { s, offset, word }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
    /// The signed diagonal test. A reset stores the new position and
    /// clears the flag. Neither an overlap nor a candidate writes a cell.
    #[inline(always)]
    pub(crate) fn candidate(
        self,
        (last, flagged): (i32, bool),
        window: i32,
        restart: impl FnOnce(i32),
    ) -> Option<(i32, i32)> {
        let here = self.s.wrapping_add(self.offset);
        if flagged {
            if here >= last {
                restart(here);
            }
            return None;
        }
        let previous = last.wrapping_sub(self.offset);
        let diff = self.s.wrapping_sub(previous);
        if diff >= window {
            restart(here);
            return None;
        }
        if diff < self.word {
            return None;
        }
        Some((previous, diff))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:596-606
    /// Record a right extension even if its score did not reach the
    /// reporting cutoff. A left-only extension keeps this seed as a hit.
    #[inline(always)]
    pub(crate) fn next(self, right: bool, end: i32) -> (i32, bool) {
        let last = if right {
            end.wrapping_sub(self.word.wrapping_sub(1))
        } else {
            self.s
        };
        (last.wrapping_add(self.offset), right)
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-61
    /// Commit the signed 31-bit position and the flag in a single store.
    #[inline(always)]
    pub(crate) fn finish(self, entry: &mut DiagStruct, right: bool, end: i32) {
        let (last, flag) = self.next(right, end);
        entry.set_raw_bits((last as u32 & DiagStruct::LAST_HIT_MASK) | (u32::from(flag) << 31));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
/// EXPERIMENT (LOSAT_X_BPHITBF, LOSAT_X_BXHITBF): the constants of the branch-free two-hit test
/// ([`XHitBf::test`]) for one subject: the diagonal offset, `2 wordsize`, `2 (window - wordsize)`
/// and `2 window`. blastp's per-hit loop, blastx's direct loop (`blastx/x_seed_scan.rs`) and
/// blastp-fast's loop on the flat compressed table (`x_seed_fused_clut.rs`) use it.
#[derive(Clone, Copy, Debug)]
pub(crate) struct XHitBf {
    diag_offset: i32,
    word2: i32,
    span2: u32,
    window2: i32,
}

impl XHitBf {
    // No NCBI counterpart: the range in which LOSAT's branch-free test gives the reference's
    // outcomes; it does not change any value NCBI computes.
    /// Whether the test gives the reference's outcomes for a subject of `length` letters scanned
    /// at `diag_offset` (BLASTP scan proof): `1 <= word_size < window`, `0 <= diag_offset` and
    /// `diag_offset + length + 2 window < 2^30`.
    pub(crate) fn fits(diag_offset: i32, length: usize, window: i32, word_size: i32) -> bool {
        let room = (1i64 << 30) - i64::from(diag_offset) - 2 * i64::from(window);
        1 <= word_size
            && word_size < window
            && 0 <= diag_offset
            && i64::try_from(length).is_ok_and(|n| n < room)
    }

    /// The test for a subject of `length` letters scanned at `diag_offset` where
    /// [`XHitBf::fits`] holds; `None` elsewhere.
    pub(crate) fn new(
        diag_offset: i32,
        length: usize,
        window: i32,
        word_size: i32,
    ) -> Option<Self> {
        Self::fits(diag_offset, length, window, word_size)
            .then(|| Self::in_range(diag_offset, window, word_size))
    }

    /// The constants for a caller that checked [`XHitBf::fits`] for the subject: there `2 window
    /// < 2^30`, so they do not overflow. The test is exact only there.
    #[inline(always)]
    pub(crate) fn in_range(diag_offset: i32, window: i32, word_size: i32) -> Self {
        Self {
            diag_offset,
            word2: word_size.wrapping_mul(2),
            span2: window.wrapping_sub(word_size).wrapping_mul(2) as u32,
            window2: window.wrapping_mul(2),
        }
    }

    /// The subject offset plus the diagonal offset, the `here` of [`XHitBf::test`].
    #[inline(always)]
    pub(crate) fn here(self, subject_offset: i32) -> u32 {
        subject_offset.wrapping_add(self.diag_offset) as u32
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:519-551
    /// The two-hit test of one hit on `entry`, with `here` = [`XHitBf::here`]: when the entry's
    /// flag is 0 and the hit is too far or overlaps, stores what [`x_test_hit`] stores and returns
    /// `true`; otherwise (a flag-1 entry or a candidate) leaves the entry and returns `false`.
    /// Exact where [`XHitBf::fits`] holds for the subject.
    #[inline(always)]
    pub(crate) fn test(self, entry: &mut DiagStruct, here: u32) -> bool {
        let raw = entry.raw_bits();
        let d2 = here.wrapping_mul(2).wrapping_sub(raw << 1) as i32;
        let candidate = (d2.wrapping_sub(self.word2) as u32) < self.span2;
        // `|`, not `||`: both tests are taken without a branch.
        if ((raw as i32) < 0) | candidate {
            return false;
        }
        entry.set_raw_bits(if d2 >= self.window2 { here } else { raw });
        true
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
// Called only where XHitBf::fits bounds here to [0, 2^30). With a signed
// 31-bit last hit, the difference fits i32, even for a cleared entry.
// A flagged cell restarts at distance zero, an ordinary cell at the
// window. A distance of at least three that did not restart can therefore
// only be an unflagged, non-overlapping pair. Return that pair directly,
// without loading or testing its diagonal a second time.
#[inline(always)]
pub(crate) fn triplet_hit(
    entry: &mut DiagStruct,
    s: i32,
    offset: i32,
    window: i32,
) -> Option<(i32, i32)> {
    let here = s + offset;
    let diff = here - entry.last_hit();
    let limit = if entry.flag() == 0 { window } else { 0 };
    let restart = diff >= limit;
    let raw = entry.raw_bits();
    entry.set_raw_bits(if restart { here as u32 } else { raw });
    ((diff >= 3) & !restart).then_some((s - diff, diff))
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
    let cell = (entry.last_hit(), entry.flag() != 0);
    TwoHit::new(subject_offset, diag_offset, word_size).candidate(cell, window, |here| {
        entry.set_last_hit(here);
        entry.set_flag(0);
    })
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
    if crosses_context(q as u32, diff, batch_start as u32) {
        q.wrapping_add(1)
    } else {
        diff
    }
}

#[cfg(test)]
#[path = "diag_entry_tests.rs"]
mod tests;
