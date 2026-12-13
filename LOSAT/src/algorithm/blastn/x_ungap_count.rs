//! LOSAT_X_BNUNGAPCOUNT (graduated 2026-10-27, always on): the exact ungapped
//! extension (`s_NuclUngappedExtendExact`) with the number of steps of each direction worked out
//! before its loop.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
//!
//! Where it runs. `extension::extend_hit_ungapped_exact_ncbi` (every caller of the exact
//! extension: blastn-short and other word sizes below 11, and the exact pass that follows
//! `extend_hit_ungapped_approx_ncbi` when its score reaches the reduced cutoff) calls
//! `extend_hit_ungapped_exact_counted`; the loop-for-loop port (`extend_hit_ungapped_exact_ported`,
//! `cfg(test)`) is the reference of the unit test below.
//!
//! Why the result is the same. The pair `(s, base)` is subject position `p = 4 * s + 3 - base`
//! (`base` is 3 minus `p` modulo 4, and `NCBI2NA_UNPACK_BASE` of `ch` and `base` is the base at
//! `p`):
//!
//! - Left. `start` / `remainder` stand for position `max(s_off - q_off, 0)`, and the loop's test
//!   (`s` above `start`, or equal to it with `base` below `remainder`) is "the position is above
//!   it". Each step moves one position down before it reads, from `s_off`, so the loop takes at
//!   most `s_off - max(s_off - q_off, 0) = min(q_off, s_off)` steps; step `i` (from 1) reads
//!   subject position `s_off - i` and query offset `q_off - i`.
//! - Right. `sf` / `remainder` stand for position `s_off + min(q_avail, s_avail)` (`q_avail`
//!   below `s_avail` picks `s_off + q_avail`, else `subject->length`, which is `s_off` plus
//!   `s_avail`), and the loop's test (`s` below `sf`, or equal to it with `base` above
//!   `remainder`) is "the position is below it". Each step reads and then moves one position up,
//!   from `s_off`, so the loop takes at most `min(q_avail, s_avail)` steps; step `i` (from 0)
//!   reads subject position `s_off + i` and query offset `q_off + i`.
//!
//! This module runs those counts as plain counted loops and reads the base at `p` as
//! `(byte[p / 4] >> (2 * (3 - p % 4))) & 3`, with the C tests (`sum` above 0, then `sum` below `X`
//! / `X_current`) and updates in the C order on the same `i32` values, so every step, every
//! exit and the four results are the C ones. The query offsets stay in `0..q_len` within the
//! counts, so the ported loops' `q_idx == 0` / `q_idx >= q_len` exits (which never fire) are not
//! needed, and the query letters are BLASTNA codes (`< 16`), so the matrix cell
//! `code * 16 + base` is in the 256-cell matrix.

use super::extension::UngappedData;

/// BLASTNA alphabet size (`blast_encoding.h:91-92`).
const BLASTNA_SIZE: usize = 16;

/// `matrix[code][base]` of the BLASTNA matrix (`code < 16`, `base < 4`).
#[inline(always)]
fn cell(matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE], code: u8, base: usize) -> i32 {
    debug_assert!((code as usize) < BLASTNA_SIZE && base < 4);
    // SAFETY: `code` is a BLASTNA letter (`< 16`) and `base` an ncbi2na base (`< 4`), so the
    // index is below 256.
    unsafe { *matrix.get_unchecked(((code as usize) << 4) | base) }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-153
/// The arguments are those of `extend_hit_ungapped_exact_ncbi`: the query buffer without its outer
/// sentinels (BLASTNA, one byte a letter), the packed subject (ncbi2na, four bases a byte, at least
/// `subject_len.div_ceil(4)` bytes), the offsets of the hit, the subject length, the X-drop as a
/// positive number and the BLASTNA matrix.
#[inline(always)]
pub(crate) fn extend_hit_ungapped_exact_counted(
    q_seq: &[u8],
    s_seq_packed: &[u8],
    q_off: usize,
    s_off: usize,
    subject_len: usize,
    x_dropoff: i32,
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
) -> UngappedData {
    extend_counted_from_word(
        q_seq,
        s_seq_packed,
        q_off,
        s_off,
        subject_len,
        x_dropoff,
        matrix,
        DirectWord::default(),
    )
}

// A direct lookup hit contains only matching, canonical letters. Both
// build_pv_direct_lookup and build_na_lookup restart at each ambiguous query
// letter, and scan_na_lookup uses the full key. Never pass this certificate
// for a database index seed or a spaced word.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:108-121
#[derive(Clone, Copy, Default)]
pub(crate) struct DirectWord {
    len: usize,
    score: i32,
    bounded: bool,
}

impl DirectWord {
    // A full-width, contiguous MB table uses the same canonical letters.
    // Only certify a run when its entire width was in the lookup key.
    #[inline]
    pub(crate) fn contiguous(k: usize, matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> Self {
        let reward = matrix[0];
        if (4..=12).contains(&k)
            && reward > 0
            && matrix[17] == reward
            && matrix[34] == reward
            && matrix[51] == reward
        {
            Self {
                len: k,
                score: reward.wrapping_mul(k as i32),
                bounded: false,
            }
        } else {
            Self::default()
        }
    }

    #[inline(always)]
    pub(crate) fn width(self) -> usize {
        self.len
    }

    #[inline]
    pub(crate) fn new(k: usize, matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> Self {
        let reward = matrix[0];
        if (4..=8).contains(&k)
            && reward > 0
            && matrix[17] == reward
            && matrix[34] == reward
            && matrix[51] == reward
        {
            Self {
                len: k,
                score: reward.wrapping_mul(k as i32),
                bounded: reward == 1
                    && (0..16).all(|q| {
                        (0..4).all(|s| {
                            let v = matrix[q * 16 + s];
                            let upper = if (q < 4 && q != s) || q == 15 { -3 } else { 1 };
                            (i32::MIN / 2..=upper).contains(&v)
                        })
                    }),
            }
        } else {
            Self::default()
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
// The maximum prefix sum and maximum loss from a prior peak over eight
// positions. A set bit means a canonical mismatch or a sentinel (-3 at
// most). Everything else, even an ambiguous query letter, gets +1.
const PREFIX: [(i32, i32); 256] = {
    let mut table = [(0, 0); 256];
    let mut mask = 0;
    while mask < 256 {
        let (mut score, mut j) = (0, 0);
        while j < 8 {
            score += if mask & (1 << j) == 0 { 1 } else { -3 };
            if score > table[mask].0 {
                table[mask].0 = score;
            }
            let loss = table[mask].0 - score;
            if loss > table[mask].1 {
                table[mask].1 = loss;
            }
            j += 1;
        }
        mask += 1;
    }
    table
};

const UNPACK: [u32; 256] = {
    let mut table = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let b = i as u8;
        table[i] = u32::from_le_bytes([b >> 6, b >> 4 & 3, b >> 2 & 3, b & 3]);
        i += 1;
    }
    table
};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1093-1144
// If the nearest four bases on each side include a mismatch, the
// two contiguous extensions sum to at most six. Only callers needing
// seven or more extra letters can reject such a word. Compare raw
// BLASTNA, including sentinels and ambiguous letters. q indexes the
// first lookup letter in the query buffer including its outer sentinel.
#[inline(always)]
pub(crate) fn both_flanks_break(
    query: &[u8],
    packed: &[u8],
    q: usize,
    s: usize,
    width: usize,
    s_range: usize,
) -> bool {
    // The second packed byte exists with five bases available at
    // every starting phase. Fall back to the scalar walk at the ends.
    if q < 4
        || s < 4
        || query.len().saturating_sub(q) < width + 4
        || s_range.saturating_sub(s) < width + 5
    {
        return false;
    }
    let four = |at: usize| {
        let i = at / 4;
        let bytes = u16::from_be_bytes([packed[i], packed[i + 1]]);
        UNPACK[((bytes >> (8 - 2 * (at % 4))) & 255) as usize]
    };
    let left = u32::from_le_bytes(query[q - 4..q].try_into().unwrap());
    let right = u32::from_le_bytes(query[q + width..q + width + 4].try_into().unwrap());
    (left != four(s - 4)) & (right != four(s + width))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
// Unpack the subject once per scanned word, independently of how many
// query positions share that key. The third byte requires a ninth base.
#[inline(always)]
fn bases_at(packed: &[u8], s: usize) -> u64 {
    let i = s / 4;
    let three = u32::from_be_bytes([0, packed[i], packed[i + 1], packed[i + 2]]);
    let pair = (three >> (8 - 2 * (s % 4))) as u16;
    u64::from(UNPACK[(pair >> 8) as usize]) | (u64::from(UNPACK[(pair & 255) as usize]) << 32)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
// The query has eight BLASTNA codes. The additions set bit 4 for
// (q != s), (q >= 4), and (q == 15), with no carries between bytes.
// Gather one bit per byte, in the order of the extension direction.
#[inline(always)]
fn mismatches<const LEFT: bool>(query: &[u8], q: usize, bases: u64) -> u8 {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let letters = u64::from_le_bytes(query[q..q + 8].try_into().unwrap());
    let bits =
        ((letters ^ bases) + 15 * ONES) & (!(letters + 12 * ONES) | (letters + ONES)) & (16 * ONES);
    let gather = if LEFT {
        0x8040_2010_0804_0201
    } else {
        0x0102_0408_1020_4080
    };
    ((bits >> 4).wrapping_mul(gather) >> 56) as u8
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
#[derive(Clone, Copy)]
pub(crate) struct Flanks {
    left: u64,
    right: u64,
    width: usize,
}

impl Flanks {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
    // The running sum after a reset is min(0, sum + cell), monotone
    // in each cell. Its negative is the loss from the best prefix so
    // far. If even the optimistic walk loses more than X, the real
    // walk must stop there or sooner. X_current on the right can only
    // tighten the test. The maximum prefix gains bound both scores.
    // In the checked matrix range no live sum can overflow on a step.
    #[inline(always)]
    pub(crate) fn rejects(self, query: &[u8], q: usize, x: i32, cutoff: i32) -> bool {
        if q < 8 || query.len().saturating_sub(q) < self.width + 8 {
            return false;
        }
        let left = mismatches::<true>(query, q - 8, self.left);
        let right = mismatches::<false>(query, q + self.width, self.right);
        let (a, da) = PREFIX[left as usize];
        let (b, db) = PREFIX[right as usize];
        da.min(db) > x && self.width as i32 + a + b < cutoff
    }
}

impl DirectWord {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
    #[inline(always)]
    pub(crate) fn flanks(
        self,
        packed: &[u8],
        s: usize,
        subject_len: usize,
        x: i32,
        cutoff: i32,
    ) -> Option<Flanks> {
        if !self.bounded
            || !(0..24).contains(&x)
            || cutoff <= self.score
            || s < 8
            || subject_len.saturating_sub(s) <= self.len + 8
        {
            return None;
        }
        Some(Flanks {
            left: bases_at(packed, s - 8),
            right: bases_at(packed, s + self.len),
            width: self.len,
        })
    }

    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn below_cutoff(
        self,
        query: &[u8],
        packed: &[u8],
        q: usize,
        s: usize,
        subject_len: usize,
        x: i32,
        cutoff: i32,
    ) -> bool {
        self.flanks(packed, s, subject_len, x, cutoff)
            .is_some_and(|flanks| flanks.rejects(query, q, x, cutoff))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(crate) fn extend_counted_from_word(
    q_seq: &[u8],
    s_seq_packed: &[u8],
    q_off: usize,
    s_off: usize,
    subject_len: usize,
    x_dropoff: i32,
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
    word: DirectWord,
) -> UngappedData {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:743-747 (the same at
    // 913-917 and 1755-1759)
    // A raw X-drop past `Int4` (`INT_MIN`, `core::x_drop`) negates to itself in NCBI's x86-64
    // build, so the extension never stops at the X-drop; LOSAT negates it the same way.
    // Such a walk can pass two of the query's sentinels (BLASTNA 15, half of `INT4_MIN` against
    // every base, blast_stat.c:1124-1127): NCBI's `Int4` sums then wrap in its x86-64 build, and
    // LOSAT's sums wrap the same way (the line's decision 22: x86-64's two's complement), also in
    // a build with overflow checks.
    let x = x_dropoff.wrapping_neg();
    debug_assert!(q_off < q_seq.len() && s_off < subject_len);
    debug_assert!(subject_len.div_ceil(4) <= s_seq_packed.len());
    let q = q_seq.as_ptr();
    let s = s_seq_packed.as_ptr();
    let mut score: i32 = 0;
    let mut sum: i32 = 0;

    // Extend to the left: min(q_off, s_off) steps at most.
    let left = q_off.min(s_off);
    let mut q_beg = q_off;
    let mut i = 0;
    while i < left {
        i += 1;
        let p = s_off - i;
        // SAFETY: p < s_off < subject_len, so byte p / 4 is in the packed subject, and
        // q_off - i < q_off < q_seq.len() (the callers' offsets of a hit; i <= left).
        let ch = unsafe { *s.add(p >> 2) };
        let code = unsafe { *q.add(q_off - i) };
        sum = sum.wrapping_add(cell(matrix, code, ((ch >> ((!p & 3) << 1)) & 3) as usize));
        if sum > 0 {
            q_beg = q_off - i;
            score = score.wrapping_add(sum);
            sum = 0;
        } else if sum < x {
            break;
        }
    }
    let q_start = q_beg;
    let s_start = s_off - (q_off - q_start);

    // Extend to the right: min(q_avail, s_avail) steps at most.
    let right = (q_seq.len() - q_off).min(subject_len - s_off);
    let mut q_end = q_off;
    sum = 0;
    let mut x_current = x;
    let mut i = 0;
    // Every confirmed diagonal cell adds the same positive reward. Each
    // step resets sum to zero, advances q_end and overwrites x_current.
    // Modular addition gives the same final score even if the left walk
    // reached INT_MAX. Start the scalar tail in that exact state.
    if word.len != 0 && word.len <= right {
        i = word.len;
        score = score.wrapping_add(word.score);
        q_end += i;
        x_current = score.wrapping_neg().max(x);
    }
    while i < right {
        let p = s_off + i;
        // SAFETY: p < s_off + right <= subject_len and q_off + i < q_off + right <= q_seq.len().
        let ch = unsafe { *s.add(p >> 2) };
        let code = unsafe { *q.add(q_off + i) };
        i += 1;
        sum = sum.wrapping_add(cell(matrix, code, ((ch >> ((!p & 3) << 1)) & 3) as usize));
        if sum > 0 {
            q_end = q_off + i;
            score = score.wrapping_add(sum);
            x_current = if score.wrapping_neg() > x {
                score.wrapping_neg()
            } else {
                x
            };
            sum = 0;
        } else if sum < x_current {
            break;
        }
    }

    UngappedData {
        q_start,
        s_start,
        length: q_end - q_beg,
        score,
    }
}

#[cfg(test)]
#[path = "x_ungap_count_tests.rs"]
mod tests;
