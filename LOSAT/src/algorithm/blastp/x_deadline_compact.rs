//! Variant E. Only whole, independent, unmasked subjects enter this ring.
//! The low 15 bits hold the next update position T in a local coordinate
//! system. Bit 15 is set during suppression. No query offset is narrowed.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-606
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-173
use super::{
    x_batch_coords_distinct, x_scan_cells_bf, BlastAaLookupTable, DiagStruct, XCell,
    XDiagCounts, XHit, X_DEFER_BUFFER, X_PACK_LANES,
};
use std::arch::x86_64::*;

const W: i32 = 40;
const WORD: i32 = 3;
const END: i32 = i16::MAX as i32;
const FLAG: u16 = 1 << 15;

#[derive(Default)]
struct Ring {
    words: Vec<u16>,
    next: i32,
}

thread_local! {
    static RING: std::cell::Cell<Ring> = const {
        std::cell::Cell::new(Ring { words: Vec::new(), next: 0 })
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
impl Ring {
    /// A previous subject can leave only T <= next, even after right extension.
    /// Reserve its successor's complete interval before the first hit so that
    /// this table cannot wrap, rebase or lose history in the middle of a scan.
    fn begin(&mut self, mask: i32, n: usize) -> i32 {
        assert!(mask >= 0 && (WORD as usize..=(END - W) as usize).contains(&n));
        let len = mask as usize + 1;
        let step = n as i32 + W;
        if len != self.words.len() || self.next + step > END {
            self.words.clear();
            self.words.resize(len, 0);
            self.next = 0;
        }
        let base = self.next;
        self.next += step;
        base
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
/// # Safety
/// AVX2 and POPCNT must be available. The caller selects the unmasked, independent
/// BLASTP scan with w=3, W=40, valid 31-bit global offset and 3..=32727 letters.
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
pub(super) unsafe fn run<K: XCell, F>(
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    n: usize,
    mask: i32,
    offset: i32,
    candidate: &mut F,
) where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    let mut ring = RING.take();
    let base = ring.begin(mask, n);
    let mut buffer = X_DEFER_BUFFER.take();
    let mut counts = XDiagCounts::default();
    x_scan_cells_bf(lookup, subject, n, |s, hits| {
        #[cfg(feature = "deadmetrics")]
        super::stats::compact_stream(hits, s);
        // SAFETY: runtime dispatch checked the CPU, the lookup provides distinct
        // query offsets and padded u16 tails, and begin reserved the entire subject.
        let found = unsafe {
            cell(hits, s, &mut ring.words, mask, base, offset, candidate, &mut buffer)
        };
        counts.add_cell(hits.len(), found);
    });
    #[cfg(feature = "deadmetrics")]
    super::stats::extra(counts.hits, if base == 0 { 2 * ring.words.len() as u64 } else { 0 });
    counts.add_to_totals();
    X_DEFER_BUFFER.set(buffer);
    RING.set(ring);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
/// # Safety
/// AVX2, in-range coordinates, and 0 <= h <= END - W. The only repeated
/// coordinates are replicas of lane zero in a masked tail.
#[inline(always)]
unsafe fn update(entries: &mut [u16], coords: [usize; 8], h: i32) -> u32 {
    // SAFETY: all eight indices have been masked to this ring.
    let read = |i: usize| unsafe { *entries.get_unchecked(coords[i]) as i16 };
    let old = _mm_setr_epi16(
        read(0), read(1), read(2), read(3), read(4), read(5), read(6), read(7),
    );
    let t = _mm_and_si128(old, _mm_set1_epi16(i16::MAX));
    let keep = _mm_cmpgt_epi16(t, _mm_set1_epi16(h as i16));
    let overlap = _mm_cmpgt_epi16(t, _mm_set1_epi16((h + W - WORD) as i16));
    // Only the sign of each word is needed. Signed saturation preserves it,
    // and the upper eight lanes of the byte mask are zero.
    let candidate = _mm_andnot_si128(_mm_or_si128(old, overlap), keep);
    let lanes = _mm_movemask_epi8(_mm_packs_epi16(candidate, _mm_setzero_si128())) as u32;
    let new = _mm_blendv_epi8(_mm_set1_epi16((h + W) as i16), old, keep);
    let mut raw = [0u16; 8];
    // SAFETY: raw has room for one register. All old values were loaded above,
    // so repeated tail entries receive the same word as the first real lane.
    _mm_storeu_si128(raw.as_mut_ptr().cast(), new);
    for (coord, word) in coords.into_iter().zip(raw) {
        *entries.get_unchecked_mut(coord) = word;
    }
    lanes
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-552
/// # Safety
/// AVX2, lanes < 256 and space for eight i32s at out.
#[inline(always)]
unsafe fn pack(query: __m256i, lanes: u32, out: *mut i32) -> usize {
    let order = _mm256_cvtepu8_epi32(_mm_loadl_epi64(
        X_PACK_LANES[lanes as usize].as_ptr().cast(),
    ));
    _mm256_storeu_si256(out.cast(), _mm256_permutevar8x32_epi32(query, order));
    lanes.count_ones() as usize
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:502-606
/// # Safety
/// AVX2 and POPCNT. Distinct query positions in the ring, padded u16 tails,
/// entries.len() > mask >= 0. The subject is covered by this ring's current interval.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn cell<H: XHit, F>(
    hits: &[H],
    s: i32,
    entries: &mut [u16],
    mask: i32,
    base: i32,
    offset: i32,
    candidate: &mut F,
    buffer: &mut Vec<i32>,
) -> u32
where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    let mut batches = hits.chunks_exact(8);
    buffer.clear();
    buffer.reserve(hits.len() + 8);
    let out = buffer.as_mut_ptr();
    let mut packed = 0usize;
    let h = base + s;
    for batch in &mut batches {
        let p = batch.as_ptr();
        // SAFETY: a full batch has exactly eight hits. Independent scalar
        // coordinate loads avoid waiting for extraction from the query register.
        let query = H::x_load8(p);
        let coords: [usize; 8] = std::array::from_fn(|i| {
            (H::x_read_volatile(p.add(i)).wrapping_sub(s) & mask) as usize
        });
        debug_assert!(x_batch_coords_distinct(&coords));
        // SAFETY: the mask bounds all indices and at most one candidate per hit
        // has been packed, leaving at least eight slots after the cursor.
        let lanes = update(entries, coords, h);
        packed += pack(query, lanes, out.add(packed));
    }
    let rest = batches.remainder();
    if !rest.is_empty() {
        let n = rest.len();
        let active = _mm256_cmpgt_epi32(
            _mm256_set1_epi32(n as i32),
            _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7),
        );
        // SAFETY: i32 tails use a masked load. The padded u16 lookup has
        // room for a full load. Unused lanes duplicate the first valid hit.
        let query = _mm256_blendv_epi8(
            _mm256_set1_epi32(rest[0].q()),
            H::x_load_tail(rest.as_ptr(), active),
            active,
        );
        let mut q = [0i32; 8];
        _mm256_storeu_si256(q.as_mut_ptr().cast(), query);
        let coords = q.map(|v| (v.wrapping_sub(s) & mask) as usize);
        debug_assert!(x_batch_coords_distinct(&coords[..n]));
        let lanes = update(entries, coords, h) & ((1u32 << n) - 1);
        packed += pack(query, lanes, out.add(packed));
    }
    // SAFETY: only the initialized prefix is exposed. A cell's distinct
    // diagonals allow deferred calls in original lane order.
    buffer.set_len(packed);
    for &q in buffer.iter() {
        let slot = &mut entries[((q.wrapping_sub(s)) & mask) as usize];
        debug_assert_eq!(*slot & FLAG, 0);
        let last = i32::from(*slot) - W - base;
        let mut entry = DiagStruct::default();
        entry.set_last_hit(last + offset);
        candidate(q, s, last, s - last, &mut entry);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:566-606
        // Keep the returned state even for rejection, an unsaved extension or
        // a callback that leaves the previous hit intact.
        let flag = entry.flag();
        let t = entry.last_hit() - offset + base + if flag == 0 { W } else { 0 };
        assert!((0..=END).contains(&t));
        *slot = t as u16 | ((flag as u16) << 15);
    }
    packed as u32
}

#[cfg(test)]
#[path = "x_deadline_compact_tests.rs"]
mod tests;
