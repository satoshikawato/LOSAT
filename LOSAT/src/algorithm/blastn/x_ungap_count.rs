//! LOSAT_X_BNUNGAPCOUNT (graduated 2026-10-27, always on): the exact ungapped
//! extension (`s_NuclUngappedExtendExact`) with the number of steps of each direction worked out
//! before its loop.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
//!
//! Where it runs. The exact extension (word sizes below 11, blastn-short among them, and the exact
//! pass that follows `extend_hit_ungapped_approx_ncbi` when its score reaches the reduced cutoff)
//! runs `walk` from two kinds of callers. The word finders of a table that is not two-stage
//! (`na_scan::scan_na_lookup` and the PAIRPARNA fold `x_pair_seed_na::fold_na_t`) call
//! `extend_counted_seed` (from their `extend_seed`; `extend_checked_seed` under a reward so large
//! that a score can pass `Int4`), with the seeds' bound (LOSAT_X_BNSEEDBOUND,
//! below; none with the switch off), which gives the walk the seed's word. Every other caller takes
//! `extend_hit_ungapped_exact_counted`, the walk without a word: `pair_extend`, `x_pair_seed` and
//! `neg_window`, the word finder of a window below 0, call it where no score can pass `Int4`
//! (`exact_extension` of `ScanBatch::int4_seeds`); they otherwise, and the finders of discontiguous words
//! (`x_pair_seed_disc`, `x_dc_fold_reg`) and the exact pass of `extend_hit_ungapped_approx_ncbi`
//! always, go through `extension::extend_hit_ungapped_exact_ncbi`. The loop-for-loop port
//! (`extend_hit_ungapped_exact_ported`, `cfg(test)`) is the reference of the unit test below.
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
//!
//! LOSAT_X_BNSEEDBOUND (in the strict set: on unless it is `0`): the word finder of a table whose
//! key is the whole word (`na_scan::scan_na_lookup` and the PAIRPARNA fold `fold_na_t`, the
//! searches whose table is not two-stage: blastn-short and the other word sizes 4 to 8 when the
//! query block is large enough for a full-width table, `coordination::choose_na_lookup_table`;
//! a two-stage table, such as blastn-short's of 6 letters for one 24-nt primer, never takes it)
//! first asks the `SeedBound` whether the walk of a seed can reach its context's cutoff at
//! all, from the eight letters on each side of the word (the proof is at `SeedBound`). A seed that
//! cannot gets what a failed extension gets (the diagonal's insert of a seed below the cutoff),
//! without the walk; any other seed is walked by `extend_counted_seed` with the word it was found
//! by (`DirectWord`), whose cells the right walk adds without reading them. `=0`: every seed is
//! walked without a word, as before.
//! LOSAT_X_BNFLANKS (in the strict set too): both ask in two stages on the same eight letters, the
//! subject's unpacked once for the seeds of a word that follow each other (`SeedBound::flanks`):
//! what a seed can reach (`SeedBound::reach`) against the batch's thresholds
//! (`SeedBound::batch_thresholds`, `batch_rejects`), then, for a seed they leave, against its
//! context's (`SeedBound::thresholds`, `context_rejects`).

use super::extension::UngappedData;
use crate::core::score_limit::{alignment_score, int4_holds, past_limit, INT4_LETTERS};
use std::sync::atomic::{AtomicU64, Ordering};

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
/// positive number and the BLASTNA matrix. `walk` without a word (its word step compiles away). Its
/// score is NCBI's `Int4`, which a long hit's can leave: the caller passes the hit to
/// `with_exact_score`, unless no score of the search can pass `Int4` (`ScanBatch::int4_seeds`).
#[inline(never)]
pub(crate) fn extend_hit_ungapped_exact_counted(
    q_seq: &[u8],
    s_seq_packed: &[u8],
    q_off: usize,
    s_off: usize,
    subject_len: usize,
    x_dropoff: i32,
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
) -> UngappedData {
    walk(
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

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-241
/// The exact extension of a hit of a table whose key is the whole word (`na_scan::scan_na_lookup`
/// and the PAIRPARNA fold `x_pair_seed_na::fold_na_t`), with the seeds' bound `seed`
/// (LOSAT_X_BNSEEDBOUND): `walk` with the word the bound gives (`SeedBound::word`), or without a
/// word for `None` (as `extend_hit_ungapped_exact_counted`). The word comes from the bound here,
/// not from the word finders. Inlined into their own extension calls (`na_scan::extend_seed`,
/// `x_pair_seed_na`'s `NaInputs::extend_seed`), which read the bound where they are called, so that
/// the finders' loops keep no value for it. For a search whose scores `Int4` holds
/// (`ScanBatch::int4_seeds`); `extend_checked_seed` is the one for the others.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(crate) fn extend_counted_seed(
    q_seq: &[u8],
    s_seq_packed: &[u8],
    q_off: usize,
    s_off: usize,
    subject_len: usize,
    x_dropoff: i32,
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
    seed: Option<&SeedBound>,
) -> UngappedData {
    walk(
        q_seq,
        s_seq_packed,
        q_off,
        s_off,
        subject_len,
        x_dropoff,
        matrix,
        seed.map_or(DirectWord::default(), SeedBound::word),
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-241
/// `extend_counted_seed` of a search with a reward so large that a hit's score can pass `Int4`:
/// the hit has the score of `with_exact_score`.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(crate) fn extend_checked_seed(
    q_seq: &[u8],
    s_seq_packed: &[u8],
    q_off: usize,
    s_off: usize,
    subject_len: usize,
    x_dropoff: i32,
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
    seed: Option<&SeedBound>,
) -> UngappedData {
    let hit = extend_counted_seed(
        q_seq,
        s_seq_packed,
        q_off,
        s_off,
        subject_len,
        x_dropoff,
        matrix,
        seed,
    );
    with_exact_score(hit, move || (q_seq, s_seq_packed, matrix))
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-241
/// The walk of `extend_hit_ungapped_exact_counted` for a hit whose word `word` certifies
/// (LOSAT_X_BNSEEDBOUND; `DirectWord::default()` certifies none): the right walk takes the word's
/// cells as the loop would and starts its loop after them.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn walk(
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
    // (a word of a `-db_soft_mask` range that ends in the last packed byte's letters past the
    // sequence starts at its length at most: a lookup word has 4 letters or more)
    debug_assert!(q_off < q_seq.len() && s_off <= subject_len);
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
        // SAFETY: p < s_off, the start of a word in the packed subject, so byte p / 4 is in it, and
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
    // The word's cells (LOSAT_X_BNSEEDBOUND): each is a match of two canonical letters, `reward`
    // (above 0), so the loop's step on it adds it to `sum` (0), finds it above 0, moves `q_end`
    // past it, adds it to `score`, sets `x_current` from `score` and resets `sum` to 0. After the
    // `len` steps `sum` is 0, `q_end` is `q_off + len` and `x_current` is that of the last
    // `score`, which is `score` plus `len` times `reward` modulo 2^32 (the loop's wrapping adds
    // give the same sum), so the loop goes on from cell `len` in the state it would have.
    if word.len != 0 && word.len <= right {
        debug_assert!((0..word.len).all(|j| {
            let p = s_off + j;
            let base = ((s_seq_packed[p >> 2] >> ((!p & 3) << 1)) & 3) as usize;
            cell(matrix, q_seq[q_off + j], base) == matrix[0]
        }));
        i = word.len;
        score = score.wrapping_add(word.score);
        q_end += word.len;
        x_current = if score.wrapping_neg() > x {
            score.wrapping_neg()
        } else {
            x
        };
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

/// The form of the exact extension without a word (`extend_hit_ungapped_exact_counted`).
pub(crate) type ExactExtension =
    fn(&[u8], &[u8], usize, usize, usize, i32, &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> UngappedData;

/// The exact extension of a search: the walk alone where `Int4` holds every score (`int4`), else
/// the walk whose long hits are scored again. `pair_extend` and `x_pair_seed` choose it before their
/// loops, `neg_window` at a seed of the exact extension, so that a seed of the approximate one asks
/// only which of the two it has, as in NCBI.
pub(crate) fn exact_extension(int4: bool) -> ExactExtension {
    if int4 {
        extend_hit_ungapped_exact_counted
    } else {
        super::extension::extend_hit_ungapped_exact_ncbi
    }
}

/// What the letters of a hit are scored from: the query, the packed subject and the matrix.
pub(crate) type HitLetters<'a> = (&'a [u8], &'a [u8], &'a [i32; BLASTNA_SIZE * BLASTNA_SIZE]);

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:194-200,222-228
/// A walk's hit, its score the mark of `score_limit` where `Int4` cannot hold it. The walks add in
/// `Int4` as NCBI's; a sum of up to `INT4_LETTERS` letters cannot pass it, so an ordinary hit costs
/// this one comparison. `letters` is asked for a longer hit only: the callers keep nothing for it
/// while they walk.
#[inline(always)]
pub(crate) fn with_exact_score<'a>(
    mut hit: UngappedData,
    letters: impl FnOnce() -> HitLetters<'a>,
) -> UngappedData {
    if hit.length > INT4_LETTERS {
        hit.score = exact_score(hit, letters);
    }
    hit
}

/// The score of a hit whose walk could have wrapped, formed again in 64 bits: the mark of a score
/// past `Int4`, else the walk's own (a walk past the query's sentinels keeps its wrapped sums), held
/// below the mark, which a wrapped sum can equal: the re-evaluation scores such a hit again.
#[cold]
#[inline(never)]
fn exact_score<'a>(hit: UngappedData, letters: impl FnOnce() -> HitLetters<'a>) -> i32 {
    let (q_seq, s_seq_packed, matrix) = letters();
    let walked = hit.score.min(i32::MAX - 1);
    // (a match, `matrix[0]`, has the largest score)
    if int4_holds(hit.length, matrix[0]) {
        return walked;
    }
    let exact: i64 = (0..hit.length)
        .map(|i| {
            let p = hit.s_start + i;
            let base = (s_seq_packed[p >> 2] >> ((!p & 3) << 1)) & 3;
            i64::from(cell(matrix, q_seq[hit.q_start + i], base as usize))
        })
        .sum();
    let score = alignment_score(exact);
    if past_limit(score) {
        score
    } else {
        walked
    }
}

/// No NCBI counterpart: reads LOSAT_X_BNSEEDBOUND once (a strict-set switch: on unless it is
/// `0`); it changes no value NCBI computes.
pub(crate) fn seed_bound_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNSEEDBOUND"))
}

/// No NCBI counterpart: reads LOSAT_X_BNFLANKS once (a strict-set switch: on unless it is `0`):
/// whether `na_scan::scan_na_lookup` and `x_pair_seed_na::fold_na_t` keep the flanks of a subject
/// word for its query offsets and ask the batch's thresholds before a seed's context; it changes
/// no value NCBI computes.
pub(crate) fn seed_flanks_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNFLANKS"))
}

/// No NCBI counterpart: the seeds that the bound rejected (`SeedBound::rejects`, and with
/// LOSAT_X_BNFLANKS `SeedBound::note`), counted only while LOSAT_X_STATS is set
/// (`SeedBound::count`).
static X_SEED_BOUND_REJECTED: AtomicU64 = AtomicU64::new(0);

/// No NCBI counterpart: the seeds of LOSAT_X_BNFLANKS by their `SeedFate`, counted with the above.
static X_SEED_FATES: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];

/// No NCBI counterpart: what became of a seed that a word finder (`na_scan::scan_na_lookup`,
/// `x_pair_seed_na::context_left`) asked the bound for with LOSAT_X_BNFLANKS: rejected by the
/// batch's thresholds, rejected by its context's, or extended.
#[derive(Clone, Copy)]
pub(crate) enum SeedFate {
    Batch,
    Context,
    Extended,
}

/// No NCBI counterpart: the summary line `main` prints at exit under LOSAT_X_STATS (`utils/xexit.rs`);
/// it prints a counter and changes no value NCBI computes.
pub(crate) fn seed_bound_print_summary() {
    if crate::utils::xstats::on() {
        let rejected = X_SEED_BOUND_REJECTED.load(Ordering::Relaxed);
        if rejected > 0 {
            crate::report::ostream::diag_line!("[X_STATS] BNSEEDBOUND rejected={}", rejected);
        }
        let [batch, context, extended] =
            [0, 1, 2].map(|fate: usize| X_SEED_FATES[fate].load(Ordering::Relaxed));
        if batch + context + extended > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BNFLANKS batch={} context={} extended={}",
                batch,
                context,
                extended
            );
        }
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:41-79 and
/// c++/src/algo/blast/core/blast_lookup.c:108-121
/// The word of a hit of a table whose key is the whole word (LOSAT_X_BNSEEDBOUND): the tables of
/// `na_scan` (`build_pv_direct_lookup`, `build_na_lookup`) list a query offset under a key only
/// where the word's letters are canonical (they restart at every other letter), and the scan
/// looks the subject's word up whole, so a hit's `len` cells are matches of canonical letters,
/// `matrix[c][c]`. That is the BLASTNA matrix's `reward` for every canonical letter where `new`
/// gives a word (`len` above 0). Never give this word for a hit whose key is shorter than the word
/// (a two-stage table, a database index's seed, a discontiguous word).
#[derive(Clone, Copy, Default)]
pub(crate) struct DirectWord {
    /// The word's length (0: no word, the plain walk).
    len: usize,
    /// `len` times `reward`, modulo 2^32 (the loop's wrapping adds).
    score: i32,
}

impl DirectWord {
    /// No NCBI counterpart: the word of `k` letters under `matrix` (none if a match of two
    /// canonical letters is not the same score above 0 for all four).
    pub(crate) fn new(k: usize, matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> Self {
        let reward = matrix[0];
        if k > 0 && reward > 0 && (1..4).all(|c| matrix[c * (BLASTNA_SIZE + 1)] == reward) {
            Self {
                len: k,
                // `k as i32` and the product are taken modulo 2^32, as the loop's `k` adds.
                score: reward.wrapping_mul(k as i32),
            }
        } else {
            Self::default()
        }
    }
}

/// No NCBI counterpart: the four bases of a byte, one a byte, first base lowest.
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

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
/// The subject bases `s..s + 8`, one a byte (byte `j` is base `s + j`). `s + 8` is at most the
/// subject's length, so bytes `s / 4` and `s / 4 + 1` are in `packed`; the third byte is read only
/// for a base past the second (`s` not a multiple of 4: then base `s + 7` is in it), and taken as 0
/// where it is past the end.
#[inline(always)]
fn bases_at(packed: &[u8], s: usize) -> u64 {
    let i = s / 4;
    let third = packed.get(i + 2).copied().unwrap_or(0);
    let three = u32::from_be_bytes([0, packed[i], packed[i + 1], third]);
    let pair = (three >> (8 - 2 * (s % 4))) as u16;
    u64::from(UNPACK[(pair >> 8) as usize]) | (u64::from(UNPACK[(pair & 255) as usize]) << 32)
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
/// The class of each of the eight cells `query[q + j]` against base `j` of `bases`, as a bit:
/// set for a pair of a canonical query letter and another base, or a sentinel (BLASTNA 15);
/// clear for a match of canonical letters or an ambiguous query letter (4 to 14). The letters are
/// BLASTNA codes (`< 16`), so the byte sums below stay within their bytes: bit 4 of
/// `(l ^ b) + 15` is `l != b`, of `!(l + 12)` is `l < 4` and of `l + 1` is `l == 15`. Bit `j` of
/// the result is the walk's step `j` (from 0): the cell nearest the word first, so for the left
/// flank (`LEFT`) byte `7 - j`, for the right one byte `j`.
#[inline(always)]
fn mismatches<const LEFT: bool>(query: &[u8], q: usize, bases: u64) -> u8 {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let letters = u64::from_le_bytes(query[q..q + 8].try_into().unwrap());
    debug_assert!(letters & (0xF0 * ONES) == 0);
    let bits =
        ((letters ^ bases) + 15 * ONES) & (!(letters + 12 * ONES) | (letters + ONES)) & (16 * ONES);
    // One bit a byte (bit 8 j); the product puts byte `7 - j` (`LEFT`) or byte `j` at bit 56 + j,
    // with no two terms on the same bit, so nothing carries.
    let gather = if LEFT {
        0x8040_2010_0804_0201
    } else {
        0x0102_0408_1020_4080
    };
    ((bits >> 4).wrapping_mul(gather) >> 56) as u8
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
/// The subject's eight bases on each side of a word (`bases_at`), from `SeedBound::flanks`.
#[derive(Clone, Copy)]
pub(crate) struct Flanks {
    left: u64,
    right: u64,
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
/// What the walk of a seed can reach on its eight cells a side (`SeedBound::reach`): the most it
/// adds to the word's score if it stops within them on both sides (`gain`, `a + b` of
/// `SeedBound`), and the largest X-drop below which it does (`loss`, the smaller of `da` and `db`).
#[derive(Clone, Copy)]
pub(crate) struct SeedReach {
    gain: i64,
    loss: i32,
}

impl SeedReach {
    /// No NCBI counterpart: a seed of which nothing is known (no thresholds reject it, as theirs
    /// are X-drops of at least 0).
    pub(crate) const UNKNOWN: Self = Self {
        gain: i64::MAX,
        loss: 0,
    };
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
/// An X-drop (0 to below `x_limit`) and a cutoff, as what it leaves above the word's score (above
/// 0), that satisfy the conditions of `SeedBound`'s proof (`SeedBound::thresholds`), or `NEVER`.
#[derive(Clone, Copy)]
pub(crate) struct SeedThresholds {
    x: i32,
    room: i64,
}

impl SeedThresholds {
    /// No NCBI counterpart: thresholds that reject no seed (no loss is above `i32::MAX`).
    const NEVER: Self = Self {
        x: i32::MAX,
        room: 0,
    };

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// Whether the exact ungapped extension of the seed of `reach` scores below the cutoff, by the
    /// proof of `SeedBound`: `false` where it does not say.
    #[inline(always)]
    pub(crate) fn reject(self, reach: SeedReach) -> bool {
        reach.loss > self.x && reach.gain < self.room
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
/// LOSAT_X_BNSEEDBOUND: the proof that the exact ungapped extension of a seed (a hit of
/// `DirectWord` `word`) cannot reach the cutoff, from the eight cells on each side of its word,
/// built once from the matrix of the search (any reward and penalty).
///
/// The walk (`walk`, with `X` the X-drop as a positive number). To the left,
/// with `cj` the cell of step `j`, `Pj` the sum of the first `j` cells and `Mj` the largest of 0
/// and `P1` .. `Pj`, `sum` after step `j` is `rj = Pj - Mj` (the smaller of 0 and the `sum` of the
/// step before plus `cj`); the walk stops at the first `j` where the `sum` of the step before plus
/// `cj` is below `-X` (for `X >= 0` the same as `rj < -X`), and its score is `M` of the step
/// before. `rj` does not fall when any cell rises (the smaller of 0 and `r + c` is monotone in `r`
/// and `c`). Let `Cj >= cj` be the largest score of a cell of its class (`U0` for a clear bit of
/// `mismatches`, `U1` for a set one), and `Rj`, `Qj` the `rj`, `Pj` of those cells. If `Rj < -X`
/// for some `j <= 8` (the largest loss from the peak of the eight cells `Cj`, `da`, is above `X`),
/// then `rj <= Rj < -X`, so the walk stops by step `j`, and its score is at most `a`, the largest
/// of 0 and `Q1` .. `Q8`. To the right the
/// word's `k` cells add `k * reward` and leave `sum` at 0; then the same holds with `b` and `db`,
/// as `x_current = max(-score, -X)` only stops the walk sooner. So the score is at most
/// `a + k * reward + b`, and below the cutoff when that is (the caller saves a hit whose score
/// is at least the cutoff).
///
/// The walk's `i32` sums are these sums: before a step `sum` is at least `-X`, so after it at
/// least `-X + c_min` (`c_min` the smallest cell, the sentinel's half of `i32::MIN`), which is
/// not below `i32::MIN` for `X < x_limit`; `score` only rises and stays at most the bound, below
/// the cutoff (`i32::MAX` at most). The table holds `(a, da)` per mask, worked out in `i64` and
/// cut at `i32::MAX`, which only weakens it (an `a` cut at `i32::MAX` is at least any cutoff).
///
/// A seed is rejected only when every condition below holds; otherwise the walk runs (each is a
/// condition of the proof for that seed, not a choice between searches; `thresholds` tests those of
/// the X-drop and the cutoff, `flanks` the subject's, `reach` the query's): `0 <= X < x_limit`
/// (`x_limit` the smaller of the largest loss of any mask, past which no mask can stop the walk
/// -- 24, 8 times 3, for reward 1 and penalty -3 -- and
/// `c_min - i32::MIN + 1`), a cutoff above `k * reward` and eight cells on each side within the
/// query buffer and the subject (`q >= 8`, `s >= 8`, `q + k + 8` and `s + k + 8` at most the
/// lengths; the walk's step counts are then at least 8 and `k + 8`). An invalid context (cutoff
/// `i32::MAX`, X-drop 0) passes them and is rejected or extended as the walk would decide.
pub(crate) struct SeedBound {
    word: DirectWord,
    /// `k * reward` in `i64`.
    word_score: i64,
    /// The X-drops at or above it never reject.
    x_limit: i64,
    /// `(a, da)` per mask of eight cells (bit `j` the class of step `j`).
    prefix: [(i32, i32); 256],
    /// LOSAT_X_STATS, read when the bound is built: `SeedBound::rejects` and `SeedBound::note`
    /// count.
    count: bool,
}

impl SeedBound {
    /// No NCBI counterpart: the bound of the seeds of a word of `k` letters under `matrix`; `None`
    /// where `DirectWord::new` gives no word.
    pub(crate) fn new(k: usize, matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> Option<Self> {
        let word = DirectWord::new(k, matrix);
        if word.len == 0 {
            return None;
        }
        // The largest cell of each class, and the smallest cell, over every query letter and
        // subject base.
        let (mut u0, mut u1, mut c_min) = (i64::MIN, i64::MIN, i64::MAX);
        for letter in 0..BLASTNA_SIZE {
            for base in 0..4 {
                let v = i64::from(matrix[letter * BLASTNA_SIZE + base]);
                let set = (letter < 4 && letter != base) || letter == BLASTNA_SIZE - 1;
                if set {
                    u1 = u1.max(v);
                } else {
                    u0 = u0.max(v);
                }
                c_min = c_min.min(v);
            }
        }
        // `(sum, peak, loss)` after the first `steps` cells, per mask of them: each step gives the
        // masks with its bit clear and set from the mask of the steps before it.
        let mut walks = [(0i64, 0i64, 0i64); 256];
        for steps in 0..8 {
            for mask in 0..1usize << steps {
                let (sum, peak, loss) = walks[mask];
                let step = |cell: i64| {
                    let sum = sum + cell;
                    let peak = peak.max(sum);
                    (sum, peak, loss.max(peak - sum))
                };
                walks[mask] = step(u0);
                walks[mask | 1 << steps] = step(u1);
            }
        }
        let cut = |v: i64| v.min(i64::from(i32::MAX)) as i32;
        let prefix = walks.map(|(_, peak, loss)| (cut(peak), cut(loss)));
        let max_loss = walks.iter().map(|walk| walk.2).max().unwrap_or(0);
        Some(Self {
            word,
            word_score: (k as i64).saturating_mul(i64::from(matrix[0])),
            x_limit: max_loss.min(c_min - i64::from(i32::MIN) + 1),
            prefix,
            count: crate::utils::xstats::on(),
        })
    }

    /// No NCBI counterpart: the word the extension of a seed takes.
    #[inline(always)]
    fn word(&self) -> DirectWord {
        self.word
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// The thresholds of a context for `SeedThresholds::reject`: its X-drop `x_dropoff` (positive)
    /// and its `cutoff`; `None` where the proof's conditions on them do not hold (see `SeedBound`),
    /// so that they reject no seed.
    #[inline(always)]
    pub(crate) fn thresholds(&self, x_dropoff: i32, cutoff: i32) -> Option<SeedThresholds> {
        let room = i64::from(cutoff) - self.word_score;
        ((0..self.x_limit).contains(&i64::from(x_dropoff)) && room > 0)
            .then_some(SeedThresholds { x: x_dropoff, room })
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// LOSAT_X_BNFLANKS: the thresholds of a whole batch, the largest of the contexts' X-drops with
    /// the smallest of their cutoffs. A seed they reject is rejected in every context: its loss is
    /// above the largest X-drop, so above the context's, and its gain below the smallest room, so
    /// below the context's; and the conditions of the proof hold for the context as they hold for
    /// the batch (`x <= X < x_limit`, `cutoff >= C > k * reward`, and an X-drop below 0 in any context
    /// gives `NEVER`). An invalid context (X-drop 0, cutoff `i32::MAX`) changes neither.
    /// `SeedThresholds::NEVER` where the conditions do not hold for the batch: each context then
    /// decides alone. `None` where they hold for no context: the bound rejects no seed.
    pub(crate) fn batch_thresholds(
        &self,
        x_dropoffs: &[i32],
        cutoffs: &[i32],
    ) -> Option<SeedThresholds> {
        x_dropoffs
            .iter()
            .zip(cutoffs)
            .find_map(|(&x_dropoff, &cutoff)| self.thresholds(x_dropoff, cutoff))?;
        let x_dropoff = x_dropoffs.iter().copied().max()?;
        let cutoff = cutoffs.iter().copied().min()?;
        let all = x_dropoffs.iter().all(|&x_dropoff| x_dropoff >= 0);
        Some(
            self.thresholds(x_dropoff, cutoff)
                .filter(|_| all)
                .unwrap_or(SeedThresholds::NEVER),
        )
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
    /// The subject's eight bases on each side of the word at subject offset `s` (of `packed`,
    /// `subject_len` bases), the same for every query offset of the word; `None` where one side has
    /// fewer.
    #[inline(always)]
    pub(crate) fn flanks(&self, packed: &[u8], s: usize, subject_len: usize) -> Option<Flanks> {
        let k = self.word.len;
        if s < 8 || subject_len < s + k + 8 {
            return None;
        }
        debug_assert!(subject_len.div_ceil(4) <= packed.len());
        Some(Flanks {
            left: bases_at(packed, s - 8),
            right: bases_at(packed, s + k),
        })
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241
    /// What the seed at query offset `q` (in `query`, the buffer the extension reads) can reach
    /// with the subject's `flanks`, whatever its thresholds: `a + b` and the smaller of `da` and `db`
    /// of `SeedBound`; `SeedReach::UNKNOWN` where the query has fewer than eight cells on a side.
    #[inline(always)]
    pub(crate) fn reach(&self, query: &[u8], q: usize, flanks: Flanks) -> SeedReach {
        let k = self.word.len;
        if q < 8 || query.len() < q + k + 8 {
            return SeedReach::UNKNOWN;
        }
        let left = mismatches::<true>(query, q - 8, flanks.left);
        let right = mismatches::<false>(query, q + k, flanks.right);
        let (a, da) = self.prefix[left as usize];
        let (b, db) = self.prefix[right as usize];
        SeedReach {
            gain: i64::from(a) + i64::from(b),
            loss: da.min(db),
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// LOSAT_X_BNFLANKS, the first question for a seed at query offset `q` (in `query`, the buffer
    /// the extension reads): whether the `batch`'s thresholds reject it on the `flanks` of its word
    /// (`flanks` of the word's subject offset; `None` rejects nothing), and what it can reach there,
    /// for `context_rejects`.
    #[inline(always)]
    pub(crate) fn batch_rejects(
        &self,
        batch: SeedThresholds,
        query: &[u8],
        q: usize,
        flanks: Option<Flanks>,
    ) -> (bool, SeedReach) {
        let reach = flanks.map_or(SeedReach::UNKNOWN, |flanks| self.reach(query, q, flanks));
        (batch.reject(reach), reach)
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// LOSAT_X_BNFLANKS, the second question, for a seed that the batch's thresholds left: whether
    /// its context's X-drop `x_dropoff` and `cutoff` reject what it can `reach`.
    #[inline(always)]
    pub(crate) fn context_rejects(&self, reach: SeedReach, x_dropoff: i32, cutoff: i32) -> bool {
        self.thresholds(x_dropoff, cutoff)
            .is_some_and(|thresholds| thresholds.reject(reach))
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// Whether the exact ungapped extension of the seed at query offset `q` (in `query`, the
    /// buffer the extension reads) and subject offset `s` (of `packed`, `subject_len` bases),
    /// with the X-drop `x_dropoff` (positive) of the seed's context, scores below `cutoff` (see
    /// `SeedBound`). `false` where the proof's conditions do not hold.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn below_cutoff(
        &self,
        query: &[u8],
        packed: &[u8],
        q: usize,
        s: usize,
        subject_len: usize,
        x_dropoff: i32,
        cutoff: i32,
    ) -> bool {
        let Some(thresholds) = self.thresholds(x_dropoff, cutoff) else {
            return false;
        };
        self.flanks(packed, s, subject_len)
            .is_some_and(|flanks| thresholds.reject(self.reach(query, q, flanks)))
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:164-241,752
    /// `below_cutoff`, which counts the seeds it rejects under LOSAT_X_STATS. Inlined into the word
    /// finders' own questions (`na_scan::seed_rejected`, `x_pair_seed_na`'s
    /// `NaInputs::seed_rejected`), which are calls.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(crate) fn rejects(
        &self,
        query: &[u8],
        packed: &[u8],
        q: usize,
        s: usize,
        subject_len: usize,
        x_dropoff: i32,
        cutoff: i32,
    ) -> bool {
        let rejected = self.below_cutoff(query, packed, q, s, subject_len, x_dropoff, cutoff);
        if rejected && self.count {
            X_SEED_BOUND_REJECTED.fetch_add(1, Ordering::Relaxed);
        }
        rejected
    }

    /// No NCBI counterpart: whether the bound counts its seeds (LOSAT_X_STATS).
    pub(crate) fn counts_seeds(&self) -> bool {
        self.count
    }

    /// No NCBI counterpart: counts a seed of LOSAT_X_BNFLANKS under LOSAT_X_STATS.
    pub(crate) fn note(&self, fate: SeedFate) {
        if self.count {
            X_SEED_FATES[fate as usize].fetch_add(1, Ordering::Relaxed);
            if !matches!(fate, SeedFate::Extended) {
                X_SEED_BOUND_REJECTED.fetch_add(1, Ordering::Relaxed);
            }
        }
    }
}

#[cfg(test)]
#[path = "x_ungap_count_tests.rs"]
mod tests;
