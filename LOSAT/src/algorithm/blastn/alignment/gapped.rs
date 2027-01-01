//! Gapped extension algorithms for BLASTN
//!
//! This module implements gapped extension algorithms with affine gap penalties,
//! including both heuristic (bidirectional) and one-directional extensions.

use super::greedy::{greedy_align_one_direction, greedy_align_one_direction_ex};
use crate::common::GapEditOp;
use crate::core::score_limit::alignment_score;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign_priv.h:120
const HSP_MAX_WINDOW: usize = 11;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:82-83 (COMPRESSION_RATIO)
const COMPRESSION_RATIO: usize = 4;

/// BLASTNA alphabet size.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1060-1068
const BLASTNA_SIZE: usize = 16;

/// Map BLASTNA codes to NCBI4NA bitmasks (degeneracy).
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:56-74
const BLASTNA_TO_NCBI4NA: [u8; BLASTNA_SIZE] =
    [1, 2, 4, 8, 5, 10, 3, 12, 9, 6, 14, 13, 11, 7, 15, 0];

/// A BLASTNA score matrix, row by row, as `build_blastna_matrix` makes it (its only maker); its cells
/// never change after.
/// No NCBI counterpart: `id`, the number of its making. Two matrices with one `id` have the same
/// cells, so a scratch recognises the matrix it last met without reading them (`x_prepare_matrix`).
#[derive(Clone, Copy)]
pub struct BlastnaMatrix {
    cells: [i32; BLASTNA_SIZE * BLASTNA_SIZE],
    id: u64,
}

impl std::ops::Deref for BlastnaMatrix {
    type Target = [i32; BLASTNA_SIZE * BLASTNA_SIZE];
    #[inline(always)]
    fn deref(&self) -> &Self::Target {
        &self.cells
    }
}

/// Round to nearest integer (half away from zero).
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/ncbi_math.c:437-441 (BLAST_Nint)
#[inline]
fn blast_nint(x: f64) -> i32 {
    if x >= 0.0 {
        (x + 0.5) as i32
    } else {
        (x - 0.5) as i32
    }
}

/// Build the BLASTNA scoring matrix from reward/penalty.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1052-1127 (BlastScoreBlkNuclMatrixCreate)
pub fn build_blastna_matrix(reward: i32, penalty: i32) -> BlastnaMatrix {
    let mut matrix = [0i32; BLASTNA_SIZE * BLASTNA_SIZE];
    let mut degeneracy = [0i32; BLASTNA_SIZE];

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1084-1099
    for index1 in 0..4 {
        degeneracy[index1] = 1;
    }
    for index1 in 4..BLASTNA_SIZE {
        let mut degen = 0;
        for index2 in 0..4 {
            if (BLASTNA_TO_NCBI4NA[index1] & BLASTNA_TO_NCBI4NA[index2]) != 0 {
                degen += 1;
            }
        }
        degeneracy[index1] = degen;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1102-1119
    for index1 in 0..BLASTNA_SIZE {
        for index2 in index1..BLASTNA_SIZE {
            let idx = index1 * BLASTNA_SIZE + index2;
            let val = if (BLASTNA_TO_NCBI4NA[index1] & BLASTNA_TO_NCBI4NA[index2]) != 0 {
                let degen = degeneracy[index2];
                let raw = ((degen - 1) * penalty + reward) as f64 / (degen as f64);
                blast_nint(raw)
            } else {
                penalty
            };
            matrix[idx] = val;
            if index1 != index2 {
                matrix[index2 * BLASTNA_SIZE + index1] = val;
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1122-1127 (gap sentinel row/column)
    for index1 in 0..BLASTNA_SIZE {
        matrix[(BLASTNA_SIZE - 1) * BLASTNA_SIZE + index1] = i32::MIN / 2;
        matrix[index1 * BLASTNA_SIZE + (BLASTNA_SIZE - 1)] = i32::MIN / 2;
    }

    static NEXT_ID: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    BlastnaMatrix {
        cells: matrix,
        id: NEXT_ID.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:56-62 (BlastGapDP)
// NCBI's cells hold `Int4` scores; a scalar port's 64-bit instance (`DpScore`) holds `i64` ones.
#[derive(Clone, Copy)]
struct BlastGapDP<S = i32> {
    best: S,
    best_gap: S,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:857-860 (MININT initialization)
const GAP_MININT: i32 = i32::MIN / 2;

/// No NCBI counterpart: the integer type in which a scalar port (`blast_align_packed_nucl_scalar`,
/// `extend_gapped_one_direction_with_traceback_scalar`,
/// `extend_gapped_reverse_with_traceback_scalar`) forms its scores, gap scores and X-drop tests.
/// `i32` is NCBI's `Int4` with NCBI's `MININT`: it runs every call that passes `dp_fits_int4` (its
/// gap costs, X-drop and scores, and the scores of the letters it is given), its rows in runs over
/// which every value they form stays in `Int4` (`DpScore::rows_in_reach`); there every sum of
/// NCBI's loops that decides a value, and NCBI's count of extra cells, stays in `Int4` (NCBI's
/// other allocation counts aside, as for `Int4Checked`) but NCBI's X-drop difference, which it
/// forms in two's complement and whose leaving `Int4` ends its run (`DpScore::below_best`), so
/// those calls compute NCBI's values, as before; where the X-drop lets NCBI's `MININT` pass its
/// X-drop test, its traceback walk checks each step for a byte that NCBI's loops did not write
/// (`Reach::walk_checked`), and elsewhere it reads only bytes they wrote. The other calls (gap
/// costs past 2^30, an X-drop that lets `MININT` pass and comes within the gap costs or the lowest
/// score of the letters the call is given of 2^31 or takes NCBI's count of extra cells past `Int4`,
/// or a matrix score below `MININT`) run `Int4Checked` from their start, and a call whose `i32`
/// rows take the best score past that reach goes on in it from the row where they stopped
/// (`Stop::Reach`): NCBI's values and NCBI's `MININT` again, each sum checked, so that a sum NCBI's
/// C code would overflow is seen; a call in which none is seen keeps that result, NCBI's. Only a
/// call in which one is seen (by `Int4Checked`, or as the `i32` instance's X-drop difference) runs
/// `i64` (PD-LOSAT-NCBI-DEFECTS exception #2251): the same loops in 64 bits, with a minus infinity
/// below every value a cell can hold (`i64::MIN / 2`), as the vector kernels have one (0 of their
/// stored values, `utils/xdrop_simd.rs`). So does a call whose traceback walk reads a byte that
/// NCBI's loops did not write in that extension (`gap_trace_script`, `DpScore::note_undefined`): no
/// overflow, but NCBI's result there is decided by memory left from earlier work (a second kind of
/// the exception, the Owner's Q-IMX-TB=A). `Int4`'s `MININT` would not do in the 64-bit loops: with
/// an X-drop past 2^30 the cells derived from it pass the X-drop test and the band spreads over the
/// whole row.
trait DpScore:
    Copy
    + Ord
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Neg<Output = Self>
    + std::ops::SubAssign
{
    /// The minus infinity of the cells (NCBI's `MININT` for `i32`).
    const MININT: Self;
    const ZERO: Self;
    /// `v` in this type.
    fn of(v: i32) -> Self;
    /// The best score of an extension, the score of an alignment, which the search keeps in `Int4`
    /// as NCBI does.
    fn score(self) -> i32;
    /// NCBI's count of extra cells, `num_extra_cells = x_dropoff / gap_extend + 3` with
    /// `x_dropoff = max(x_drop, gap_open + gap_extend)` (`gap_extend > 0`), as a count of cells: it
    /// sizes the scratch's memory (`dp_mem_alloc`), which outlives the run.
    fn extra_cells(gap_open: Self, gap_extend: Self, x_drop: Self) -> usize;
    /// The scratch's cells of this type (`GapAlignScratch::dp_mem`, `dp_mem_checked`,
    /// `dp_mem_wide`).
    fn cells<'a>(
        narrow: &'a mut Vec<BlastGapDP<i32>>,
        checked: &'a mut Vec<BlastGapDP<Int4Checked>>,
        wide: &'a mut Vec<BlastGapDP<i64>>,
    ) -> &'a mut Vec<BlastGapDP<Self>>;
    /// Whether this run met a step that NCBI's C code does not define (`Int4Checked`: a sum past
    /// `Int4`) or a traceback read that `note_undefined` noted; its result is then dropped. Never
    /// for the other types.
    #[inline(always)]
    fn undefined() -> bool {
        false
    }
    /// A traceback read of a byte that NCBI's loops did not write in this extension, or a step
    /// below row or column 0 (`gap_trace_script`, the walks' `leaves`), in a run whose walk is
    /// `checked` (`Reach::walk_checked`): `Int4Checked` notes it (NCBI's walk reads memory left
    /// from earlier work, or outside its rows, there) and gives true, whatever `checked`; `i32`
    /// gives `checked`, so that in a call whose X-drop lets NCBI's `MININT` pass the walk ends and
    /// the run ends (`Stop::Undefined`); `i64` gives false, and the walk keeps its checks.
    #[inline(always)]
    fn note_undefined(_checked: bool) -> bool {
        false
    }
    /// NCBI's `best_score - score` of its X-drop test (`blast_gapalign.c:601`, `:3157`). For `i32`
    /// it is formed in two's complement (`wrapping_sub`): where NCBI's difference leaves `Int4` (a
    /// score more than 2^31 - 1 below the best score, which a best score past `2^31 - 1 - max(2^30,
    /// x + goe)` can meet: `dp_fits_int4` (b)) it wraps below 0, so the cell takes the kept branch,
    /// whose test of a new best score (a difference below 0) finds there a score not above the best
    /// score and ends the run (`Stop::Undefined`): NCBI's C code does not define it. Checked for
    /// `Int4Checked` (`DpScore::undefined`) and exact for `i64`.
    #[inline(always)]
    fn below_best(best_score: Self, score: Self) -> Self {
        best_score - score
    }
    /// The last row of the `m` rows that the loops run from row `next` on before they look at the
    /// best score `best` again. For `i32`, NCBI's code, the rows from whose start every value a row
    /// forms stays in `Int4`: a row forms values of at most the best score before it plus
    /// `reach.rise`, so the rows run while the best score at their start is at most `reach.room`
    /// (`dp_fits_int4`), or `None` when not one row is left: the run then ends, and `Int4Checked`
    /// goes on from its rows (`Stop::Reach`, `dp_wide`). Every row for the other types, whose sums
    /// are checked (`Int4Checked`) or cannot leave 64 bits.
    #[inline(always)]
    fn rows_in_reach(_best: Self, _reach: Reach, _next: usize, m: usize) -> Option<usize> {
        Some(m)
    }
}

impl DpScore for i32 {
    const MININT: i32 = GAP_MININT;
    const ZERO: i32 = 0;
    #[inline(always)]
    fn of(v: i32) -> i32 {
        v
    }
    #[inline(always)]
    fn score(self) -> i32 {
        self
    }
    #[inline(always)]
    fn extra_cells(gap_open: i32, gap_extend: i32, x_drop: i32) -> usize {
        // in `Int4`, where `dp_fits_int4` keeps it (at least 3)
        (x_drop.max(gap_open + gap_extend) / gap_extend + 3) as usize
    }
    #[inline(always)]
    fn cells<'a>(
        narrow: &'a mut Vec<BlastGapDP<i32>>,
        _checked: &'a mut Vec<BlastGapDP<Int4Checked>>,
        _wide: &'a mut Vec<BlastGapDP<i64>>,
    ) -> &'a mut Vec<BlastGapDP<i32>> {
        narrow
    }
    #[inline(always)]
    fn note_undefined(checked: bool) -> bool {
        checked
    }
    #[inline(always)]
    fn below_best(best_score: i32, score: i32) -> i32 {
        best_score.wrapping_sub(score)
    }
    #[inline(always)]
    fn rows_in_reach(best: i32, reach: Reach, next: usize, m: usize) -> Option<usize> {
        if reach.rise == 0 {
            // no row needs counting
            return Some(m);
        }
        // the rows that start at a best score of at most `reach.room`: from `best`, row `next` and
        // `(room - best) / rise` more (`best` is 0 at row 1, so row 1 always runs)
        let left = reach.room - i64::from(best);
        if left < 0 {
            return None;
        }
        let rows = usize::try_from(left / reach.rise)
            .unwrap_or(usize::MAX)
            .saturating_add(1);
        Some(m.min((next - 1).saturating_add(rows)))
    }
}

impl DpScore for i64 {
    const MININT: i64 = i64::MIN / 2;
    const ZERO: i64 = 0;
    #[inline(always)]
    fn of(v: i32) -> i64 {
        i64::from(v)
    }
    #[inline(always)]
    fn score(self) -> i32 {
        alignment_score(self)
    }
    #[inline(always)]
    fn extra_cells(gap_open: i64, gap_extend: i64, x_drop: i64) -> usize {
        // with `x_dropoff` the larger of the X-drop (at most `i32::MAX`) and `gap_open +
        // gap_extend` (at most `2^32 - 2`) and `gap_extend` at least 1: at most `2^31 + 3` with a
        // gap extension of 1 and `(2^32 - 2) / 2 + 3` with one of 2 or more, which `usize` holds on
        // every target
        (x_drop.max(gap_open + gap_extend) / gap_extend + 3) as usize
    }
    #[inline(always)]
    fn cells<'a>(
        _narrow: &'a mut Vec<BlastGapDP<i32>>,
        _checked: &'a mut Vec<BlastGapDP<Int4Checked>>,
        wide: &'a mut Vec<BlastGapDP<i64>>,
    ) -> &'a mut Vec<BlastGapDP<i64>> {
        wide
    }
}

/// No NCBI counterpart: NCBI's `Int4` arithmetic of the scalar ports, each sum checked (`DpScore`):
/// NCBI's values in `Int4`, with NCBI's `MININT` (half of `INT4_MIN`), so that every value is the
/// one NCBI computes for as long as no sum leaves `Int4`. Each sum and difference whose exact value
/// leaves `Int4` (the operation's overflow, `Int4Checked::seen`) sets `NCBI_UNDEFINED` (undefined
/// behaviour in NCBI's C code; NCBI's binaries wrap it) and gives the bound of `Int4` that the
/// exact value passed (the operation saturates); `dp_wide` then drops the run's result. Past that
/// operation its values are not NCBI's (nor were they when it held them in 64 bits), and what they
/// leave in the scratch is never read as NCBI's: a later walk reads only bytes its own extension
/// wrote, or ends (`gap_trace_script`), and this run's own walk, which starts after a note only if
/// that fell in the last row's band extension, gives a result that is dropped; no row's end after
/// the note moves the scratch's count of memory (`dp_mem_alloc`, `gap_dp_reserve_band`), and NCBI's
/// count of extra cells, which sizes that memory before the first row, is formed exactly
/// (`DpScore::extra_cells`). The value is held at the bound so that row 0 and the band's extension
/// end where the exact values do. Two kinds of NCBI's sums are not checked as NCBI forms them, as
/// they decide no value of an alignment: the sum past the last column (`next_score` of
/// column `N`, never used: NCBI adds the score of its sentinel letter there, half of `INT4_MIN`,
/// where the ports add that of code 0), and NCBI's allocation counts (`num_extra_cells + 100`, `2 *
/// dp_mem_alloc`, `s_GapGetState`'s `length + length / 3`; in `usize` here), which decide how much
/// memory NCBI asks for. The ports' own sum at column `N` (the cell plus the score of code 0) is
/// checked: in a row of letter A, a cell within one reward of 2^31 makes it leave `Int4` where
/// NCBI's sum fits, and in a row of any other letter a cell within one penalty of -2^31 makes it
/// leave `Int4` (NCBI's own sum there leaves it too, but it is one of the unchecked ones); such a
/// defined NCBI run counts as undefined and takes the 64-bit loops (line RG-XT's model: the same
/// alignment in each such run with rewards below 2^30, which every command line keeps; from the
/// command line the first needs over 65,536 matched bases at a reward of 32767, the second a kept
/// cell within 32,768 of -2^31, so a raw X-drop near 2^31). Its cells are the size of the `Int4`
/// instance's, and each checked operation adds one branch on its overflow, noted by an inlined
/// store, not a call, which would spill the loop's registers.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Int4Checked(i32);

thread_local! {
    /// No NCBI counterpart: whether the current `Int4Checked` run met a sum past `Int4` or a
    /// traceback read of a byte NCBI's loops did not write (`DpScore::undefined`); reset by
    /// `dp_wide`.
    static NCBI_UNDEFINED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

impl Int4Checked {
    /// An operation's value (`v`, its result in two's complement), or, where its exact value left
    /// `Int4` (`past`, the operation's overflow), the bound of `Int4` that the exact value passed,
    /// noted (`NCBI_UNDEFINED`): the result of an overflowing sum or difference, or of negating
    /// `INT4_MIN`, has the sign opposite to the exact value's, so `(v >> 31) ^ i32::MIN` is that
    /// bound. One branch, not taken while NCBI's run is defined; the note is a store, inlined.
    #[inline(always)]
    fn seen((v, past): (i32, bool)) -> Int4Checked {
        if past {
            NCBI_UNDEFINED.set(true);
            return Int4Checked((v >> 31) ^ i32::MIN);
        }
        Int4Checked(v)
    }
}

impl std::ops::Add for Int4Checked {
    type Output = Int4Checked;
    #[inline(always)]
    fn add(self, rhs: Int4Checked) -> Int4Checked {
        Int4Checked::seen(self.0.overflowing_add(rhs.0))
    }
}

impl std::ops::Sub for Int4Checked {
    type Output = Int4Checked;
    #[inline(always)]
    fn sub(self, rhs: Int4Checked) -> Int4Checked {
        Int4Checked::seen(self.0.overflowing_sub(rhs.0))
    }
}

impl std::ops::Neg for Int4Checked {
    type Output = Int4Checked;
    #[inline(always)]
    fn neg(self) -> Int4Checked {
        Int4Checked::seen(self.0.overflowing_neg())
    }
}

impl std::ops::SubAssign for Int4Checked {
    #[inline(always)]
    fn sub_assign(&mut self, rhs: Int4Checked) {
        *self = Int4Checked::seen(self.0.overflowing_sub(rhs.0));
    }
}

impl DpScore for Int4Checked {
    const MININT: Int4Checked = Int4Checked(GAP_MININT);
    const ZERO: Int4Checked = Int4Checked(0);
    #[inline(always)]
    fn of(v: i32) -> Int4Checked {
        Int4Checked(v)
    }
    #[inline(always)]
    fn score(self) -> i32 {
        // NCBI's while the run is defined; the result of another run is dropped
        self.0
    }
    #[inline(always)]
    fn extra_cells(gap_open: Int4Checked, gap_extend: Int4Checked, x_drop: Int4Checked) -> usize {
        // as `i64` forms it, from the gap costs and the X-drop, whose values are exact (where
        // `gap_open + gap_extend` leaves `Int4` the run's own `x_dropoff` holds `INT4_MAX`), and
        // noted where it leaves `Int4`
        let count = <i64 as DpScore>::extra_cells(
            i64::from(gap_open.0),
            i64::from(gap_extend.0),
            i64::from(x_drop.0),
        );
        if i32::try_from(count).is_err() {
            NCBI_UNDEFINED.set(true);
        }
        count
    }
    #[inline(always)]
    fn cells<'a>(
        _narrow: &'a mut Vec<BlastGapDP<i32>>,
        checked: &'a mut Vec<BlastGapDP<Int4Checked>>,
        _wide: &'a mut Vec<BlastGapDP<i64>>,
    ) -> &'a mut Vec<BlastGapDP<Int4Checked>> {
        checked
    }
    #[inline(always)]
    fn undefined() -> bool {
        NCBI_UNDEFINED.get()
    }
    #[inline(always)]
    fn note_undefined(_checked: bool) -> bool {
        NCBI_UNDEFINED.set(true);
        true
    }
}

/// No NCBI counterpart: how far the rows of a scalar port's `Int4` instance may take the best score
/// (`dp_fits_int4`, `DpScore::rows_in_reach`): `room`, the largest best score from which a row forms
/// only values in `Int4` (2^31 - 1 less the matrix's largest score), and `rise`, the most a row can
/// raise the best score (the matrix's largest score), or 0 when the call's lengths keep the best
/// score within `room` whatever the sequences; and `walk_checked`, whether the call's X-drop lets
/// NCBI's `MININT` pass its X-drop test, so that a kept cell can derive from it and the traceback
/// walk checks each step for a byte NCBI's loops did not write (`DpScore::note_undefined`,
/// `dp_fits_int4` (c)).
#[derive(Clone, Copy)]
struct Reach {
    room: i64,
    rise: i64,
    walk_checked: bool,
}

/// No NCBI counterpart: the rows of a scalar port's run: their reach (`Reach`), and `from`, the rows
/// that a run of the `Int4` instance ran before it stopped at its reach, from which a run on
/// `Int4Checked` goes on (`dp_wide`), or `None` for a run from the call's start.
#[derive(Clone, Copy)]
struct Rows {
    reach: Reach,
    from: Option<RowsDone>,
}

/// `Rows` from the call's start with no bound on the rows: the runs of `Int4Checked` and of the
/// 64-bit loops, whose sums are checked or cannot leave 64 bits (and whose walks check each step or
/// need no check), and in the tests the `Int4` instance with every row (its walk unchecked: dev's
/// code, but that a wrapped X-drop difference ends its run).
const EVERY_ROW: Rows = Rows {
    reach: Reach {
        room: i64::MAX,
        rise: 0,
        walk_checked: false,
    },
    from: None,
};

/// No NCBI counterpart: a scalar port's row loop at its top, `a_index` rows done (`best_score`,
/// `a_offset`, `b_offset`, `first_b_index` and `b_size` as NCBI's loop keeps them; `dp_cells` the
/// score-only port's count of cells, `edit_script_num_rows` a traceback port's count of rows NCBI
/// has room for), as a run of the `Int4` instance leaves it when its rows reach the end of their
/// reach (`Stop::Reach`). Its cells (`GapAlignScratch::dp_mem`), and for a traceback its rows of
/// the edit script (`trace_rows`), stay in the scratch; `Int4Checked`, whose values and `MININT`
/// are those of `i32`, goes on from here (`GapAlignScratch::copy_int4_cells`, `dp_wide`), as its
/// own run from the start would at this row.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RowsDone {
    a_index: usize,
    best_score: i32,
    a_offset: usize,
    b_offset: usize,
    first_b_index: usize,
    b_size: usize,
    dp_cells: usize,
    edit_script_num_rows: usize,
}

/// No NCBI counterpart: why a run of a scalar port gives no result.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Stop {
    /// The `Int4` instance's rows reached the end of their reach (`DpScore::rows_in_reach`): the
    /// next row could form a value past `Int4`.
    Reach(RowsDone),
    /// NCBI's C code does not define the run: a sum past `Int4` (`Int4Checked`, or NCBI's X-drop
    /// difference in the `i32` instance, `DpScore::below_best`) or a traceback read of a byte that
    /// NCBI's loops did not write (`DpScore::note_undefined`).
    Undefined,
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1122-1127
/// BLASTNA's gap letter, whose row and column of the matrix hold NCBI's `MININT`
/// (`build_blastna_matrix`).
const GAP_LETTER: u8 = (BLASTNA_SIZE - 1) as u8;

/// No NCBI counterpart: the smallest and the largest score of a matrix, and `low_letters`, the
/// smallest score of its letters but the gap letter (rows and columns 0 to 14: `GAP_LETTER`'s hold
/// `MININT`) (`dp_fits_int4`), made at the first scalar call of a scratch with that matrix and kept
/// with its tables (`XMatrix::bounds`).
#[derive(Clone, Copy)]
struct MatrixBounds {
    low: i32,
    high: i32,
    low_letters: i32,
}

impl MatrixBounds {
    fn of(matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE]) -> MatrixBounds {
        let (low, high) = matrix.iter().fold((i32::MAX, i32::MIN), |(low, high), &v| {
            (low.min(v), high.max(v))
        });
        let letters = usize::from(GAP_LETTER);
        let low_letters = matrix
            .chunks_exact(BLASTNA_SIZE)
            .take(letters)
            .flat_map(|row| &row[..letters])
            .fold(i32::MAX, |low, &v| low.min(v));
        MatrixBounds {
            low,
            high,
            low_letters,
        }
    }
}

/// No NCBI counterpart: whether `letters` hold the gap letter or a code past it (`dp_fits_int4`):
/// one pass over them without an early exit, which the compiler turns into vector code.
#[inline]
fn reads_gap_letter(letters: &[u8]) -> bool {
    letters.iter().fold(0u8, |top, &c| top.max(c)) >= GAP_LETTER
}

/// No NCBI counterpart: the letters of `seq` at the places `first..=last` (`isize`, so that a place
/// before `seq` can be named), those inside `seq`: where a port reads past `seq` it reads code 0.
fn letters_at(seq: &[u8], first: isize, last: isize) -> &[u8] {
    let first = usize::try_from(first.max(0)).unwrap_or(0);
    match usize::try_from(last) {
        Ok(last) if first <= last && first < seq.len() => &seq[first..=last.min(seq.len() - 1)],
        _ => &[],
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3063-3074,3095-3105,3146-3172
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:423-429,476-489,601-628
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:656-675,689-726
/// No NCBI counterpart: whether a scalar port runs its `Int4` instance (`DpScore`), NCBI's code,
/// for a call of `m` rows and `n` columns with these gap costs, X-drop and matrix scores (`bounds`)
/// that is given the letters `letters` (those of its rows and of its columns: every letter its rows
/// can read, a superset of those they read, as the X-drop or a fence can end them first), and how
/// far its rows may take the best score (`Reach`). With `goe = gap_open + gap_extend`, `x` the
/// X-drop of the loops (`x_dropoff`: `x_drop`, at least `goe`), `max_m` the matrix's largest score
/// (0 or more) and `low` the lowest score of the letters the call is given (that of the letters but
/// the gap letter, `MatrixBounds::low_letters`, or, in a call given the gap letter, whose scores
/// are NCBI's `MININT`, or a code past it, the matrix's lowest), it does when `gap_open >= 0`,
/// `gap_extend >= 0`, `2 * goe + gap_extend <= 2^30`, every score of the matrix is at least NCBI's
/// `MININT` (-2^30), and `x + max_m < 2^30` or `x + max(goe + gap_extend, -low) <= 2^31` with `x /
/// gap_extend + 3`, NCBI's count of extra cells (`num_extra_cells`, which the instance forms in
/// `Int4`), at most `2^31 - 1` (at a gap extension of 1 an X-drop of 2^31 - 3 or more passes it).
/// From `x + max_m >= 2^30` on NCBI's `MININT` can pass the X-drop test, and the instance's
/// traceback walk checks each step (`Reach::walk_checked`; the letters are scanned only then). Its
/// rows run while the best score at a row's start is at most `room = 2^31 - 1 - max_m`
/// (`DpScore::rows_in_reach`): from a best score `b` that row and the next `(room - b) / max_m` run
/// before the loops look at it again, and with `max_m * min(m, n) <= room` every row runs at once.
/// A call past these bounds runs `dp_wide` from its start, and a call whose best score passes
/// `room` goes on in `dp_wide` from the row where its `Int4` rows stopped (`Stop::Reach`): on
/// `Int4Checked` (NCBI's values, each sum checked), and on 64 bits where NCBI's sums leave `Int4`
/// (PD-LOSAT-NCBI-DEFECTS exception #2251) or its traceback walk reads a byte its loops did not
/// write (`gap_trace_script`; the Owner's Q-IMX-TB=A), the walk of a checked `Int4` run included.
///
/// Under these bounds, with the rows so run, every sum of NCBI's loops that decides a value, and
/// NCBI's count of extra cells, stays in `Int4` (NCBI's other allocation counts aside, which the
/// ports form in `usize` and which decide how much memory it asks for, as for `Int4Checked`) but
/// NCBI's X-drop difference, which the `Int4` instance sees leave `Int4` and ends its run at
/// (`DpScore::below_best`), and the traceback reads only bytes its loops wrote or, in a checked
/// walk, ends the run where it would read another, so the `Int4` instance computes NCBI's result,
/// or ends where NCBI's run is not defined:
/// (a) Where `x + max_m < 2^30`, no value derived from `MININT` is kept. `MININT` is held by a
///     dropped cell, by the band's sentinel and, at the start of each row, by `score` and
///     `score_gap_row`; a cell set to it passes on only its diagonal step (the gap values of a
///     dropped cell are not updated), so such a value is at most `MININT + max_m`, and with
///     `best_score >= 0` the X-drop test drops it (`best_score - value >= 2^30 - max_m > x`), or
///     the difference leaves `Int4` and the run ends.
/// (b) No other such sum leaves `Int4`. A cell holds `MININT` or a value of at least `best_score -
///     x >= -x` (a kept cell, row 0 and the band); a gap value (`best_gap`, `score_gap_row`) is
///     `MININT` or at least such a value minus `goe`, and minus `gap_extend` it stays at or above
///     -2^31 (`x + goe + gap_extend <= 2^31`, which `x < 2^30` gives, and `goe + gap_extend <=
///     2^30`); a cell plus a score the call reads is at least `-x + low` or `MININT + MININT`, at
///     or above -2^31 (`x - low <= 2^31`, which `x < 2^30` gives for every score of the matrix); a
///     cell's score, the largest of its candidates, is at least its column gap, so at least
///     `-max(2^30, x + goe)`. A cell's candidates are a cell of the row above plus a matrix score
///     and gaps from cells of its own two rows, which only cost, so every value that a row forms,
///     each cell plus a matrix score included (also past the last column), is at most the best
///     score before the row plus `max_m`, and no best score passes `max_m * min(m, n)` (a path from
///     the origin takes at most `min(m, n)` diagonal steps). So the runs of rows keep every such
///     value between -2^31 and `room + max_m = 2^31 - 1`. The X-drop difference `best_score -
///     score` is at least `-max_m` and at most `best_score + max(2^30, x + goe)`, below 2^32 (`x +
///     goe <= 2^31`), and in `Int4` while the best score is at most `2^31 - 1 - max(2^30, x +
///     goe)`; past that a score near the lowest takes it past `Int4`, where it wraps below 0 and
///     the cell takes the kept branch, whose test of a new best score (a difference below 0) finds
///     a score not above the best score: the run ends there (`Stop::Undefined`). NCBI's count of
///     extra cells, `x / gap_extend + 3`, is below `2^30 + 3` where `x + max_m < 2^30`; from there
///     the bound keeps it in `Int4`. It leaves `Int4` only at a gap extension of 1 with
///     `x >= 2^31 - 3`, which the sums' bound lets in where `max(goe + gap_extend, -low) <= 3` (gap
///     costs 0/1 or 1/1 and no letter's score below -3): such a call runs `Int4Checked`, which sees
///     the count leave `Int4`, and then the 64-bit loops (review RV_IMX9 R9-1; the `Int4`
///     instance's count would stop a debug build there and wrap in a release build).
/// (c) Where `x + max_m < 2^30`, the traceback walk reads only bytes that the loops wrote, and
///     steps neither below row 0 nor below column 0. By (a) a kept cell's score is the candidate
///     its script names, given by a kept cell, row 0 or the band: a candidate from the stale gap
///     value of a dropped cell is below the threshold that dropped it (`best_score` only grows),
///     and so is dropped too; a gap that the walk follows through an extend flag was extended from
///     the kept cell before it (the extension of a stale or `MININT` gap value is below the
///     threshold as well). A row's first cell is kept only through its column gap (its other
///     candidates are `MININT`), so the walk leaves it upwards; it never reaches a row's sentinel
///     column (the byte that NCBI counts and does not write) or a byte before a row's first cell.
///     From `x + max_m >= 2^30` on a kept cell can hold a value derived from `MININT`, from which
///     NCBI's walk can reach such a byte or step below row or column 0 (Q-IMX-TB=A): there the
///     `Int4` instance's walk checks each step as `Int4Checked`'s does and ends the run at such a
///     step (`gap_trace_script`, the walks' `leaves`; `Stop::Undefined`), whose values
///     `Int4Checked` shares, and the 64-bit loops run the call from its start, as after
///     `Int4Checked`'s run.
/// (Tests: `int4_and_wide_instances_agree_below_the_bound`,
/// `dp_fits_int4_bounds_the_gap_costs_the_x_drop_and_the_scores`,
/// `long_calls_keep_the_int4_instance_while_their_best_score_stays_in_reach`,
/// `int4_rows_past_their_reach_go_on_in_int4_checked`,
/// `x_drops_where_mininit_passes_keep_the_int4_instance`,
/// `calls_reading_the_gap_letter_bound_the_x_drop_by_its_mininit`,
/// `x_drops_whose_count_of_cells_leaves_int4_take_the_64_bit_loops`.)
/// Every call of an ordinary search passes and runs its rows at once: its gap costs are those of
/// NCBI's tables, its X-drop is far below 2^30, and with `-reward 2` an extension would need more
/// than 10^9 letters on both sides to count its rows. The vector kernels take nearly every call in
/// any case; they decline one whose matrix has a score above their `MAX_M32` (32767) or whose
/// X-drop reaches 2^30 less `MAX_M32`, or that meets a letter pair of -32768 or less, and such calls
/// come here (line RG-XT item imx-i32-walk-panic: with
/// scores near NCBI's limit for one letter, such as `-reward 30000 -penalty -40000`, and an
/// `-xdrop_gap_final` of about 6 x 10^4 bits or more, dev's `Int4` instance could stop at an
/// overflowing sum in a debug build, stop at a traceback read outside its rows, write without a
/// word an alignment read from a byte that its loops did not write, or walk without end). With such
/// scores and the search's X-drops, a scalar port's call on long sequences (both of 71,582 letters or more at
/// `-reward 30000`) runs its rows in runs of at most 71,582 and keeps the `Int4` instance unless
/// its best score passes `room`, from where one more matched letter takes the alignment's score
/// past `Int4` (line RG-XT row bn-score-past-int4). A bound on the call's lengths alone had sent
/// such calls to the checked loops (review RV_IMX6 R6-1), and a reach of `2^31 - 1 - max(2^30, x +
/// goe)`, which kept NCBI's X-drop difference in `Int4` by the bound alone, had sent a call whose
/// best score came within the largest score of it (over 35,790 matched letters at `-reward 30000`)
/// to them from its start, its `Int4` rows thrown away (review RV_IMX7 R7-1). With X-drops at which
/// `MININT` passes, such as `-xdrop_gap 80000 -xdrop_gap_final 80000` at `-reward 30000 -penalty
/// -30000 -gapopen 90000 -gapextend 60000` (raw 1526195626), a scalar port's call keeps the `Int4` instance while
/// the X-drop stays `max(goe + gap_extend, -low)` below 2^31 (and NCBI's count of extra cells in
/// `Int4`); a bound of `x + max_m < 2^30` alone had sent every such call to `Int4Checked` (15 % to
/// 19 % more instructions than dev on p4ab row `pxd`, the same output).
///
/// Past the gap-cost bound NCBI's own sums leave `Int4` from `2 * goe + gap_extend > 2^31` on (row
/// 1, column 1 of every extension computes `score_gap_col - gap_extend = -2 * goe - gap_extend`),
/// and between 2^30 and 2^31 a cell's score can be as low as `-2 * goe` (a column gap next to the
/// gap letter), so that `best_score - score` leaves `Int4` with alignment scores far below those of
/// other gap costs. Where the sums stay in `Int4`, NCBI's `MININT` can pass the X-drop test (when
/// `x_dropoff` plus a matrix score reaches 2^30) and decide cells, scripts and scores that the
/// 64-bit loops' deeper minus infinity drops: `Int4Checked` keeps NCBI's values there, and under
/// the gap-cost bound, for an X-drop at which `MININT` passes, the `Int4` instance, whose `MININT`
/// is NCBI's, does.
#[inline(always)]
fn dp_fits_int4(
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    bounds: MatrixBounds,
    m: usize,
    n: usize,
    letters: [&[u8]; 2],
) -> Option<Reach> {
    let (go, ge) = (i64::from(gap_open), i64::from(gap_extend));
    if go < 0 || ge < 0 || 2 * (go + ge) + ge > 1 << 30 {
        return None;
    }
    let goe = go + ge;
    let x = i64::from(x_drop).max(goe);
    let max_m = i64::from(bounds.high.max(0));
    if bounds.low < GAP_MININT {
        return None;
    }
    // (a): where NCBI's `MININT` can pass the X-drop test, (b)'s sums below 0 bound the X-drop by
    // the gap costs and the lowest score of the letters the call is given, and so does NCBI's count
    // of extra cells, which the instance forms in `Int4` (below 2^30 it stays far inside `Int4`);
    // (c) checks the walk
    let walk_checked = x + max_m >= 1 << 30;
    if walk_checked {
        let low = if letters.into_iter().any(reads_gap_letter) {
            bounds.low
        } else {
            bounds.low_letters
        };
        if x + (goe + ge).max(-i64::from(low)) > 1 << 31
            || (ge > 0 && x / ge + 3 > i64::from(i32::MAX))
        {
            return None;
        }
    }
    let room = i64::from(i32::MAX) - max_m;
    let diagonal = i64::try_from(m.min(n)).unwrap_or(i64::MAX);
    let rise = if max_m.saturating_mul(diagonal) <= room {
        0
    } else {
        max_m
    };
    Some(Reach {
        room,
        rise,
        walk_checked,
    })
}

/// No NCBI counterpart: a scalar port for the calls past `dp_fits_int4` (`int4` `None`: no `Int4`
/// run) and for those whose `Int4` run ended (`int4`, why): `ncbi`, its run on `Int4Checked`,
/// NCBI's values, from the call's start, or, after `Stop::Reach`, from the rows that the `Int4`
/// run had done, its cells copied into `Int4Checked`'s (`GapAlignScratch::copy_int4_cells`; `n` the
/// call's columns), which gives what its run from the start would; its result unless that run met
/// a sum past `Int4` or a traceback read of a byte NCBI's loops did not write
/// (`DpScore::undefined`; the run then ends with `Stop::Undefined` or is dropped), and then, or
/// where the `Int4` run saw NCBI's X-drop difference leave `Int4` (`Stop::Undefined`), `exact`, its
/// run on `i64` from the call's start (PD-LOSAT-NCBI-DEFECTS exception #2251, `DpScore`), which ends
/// every call with a result. Never inlined and marked cold, so that the caller's own code, which
/// runs the `Int4` instance for every call of an ordinary search, is laid out as before.
#[cold]
#[inline(never)]
fn dp_wide<R>(
    gap_scratch: &mut GapAlignScratch,
    int4: Option<Stop>,
    n: usize,
    ncbi: impl FnOnce(&mut GapAlignScratch, Rows) -> Result<R, Stop>,
    exact: impl FnOnce(&mut GapAlignScratch) -> Result<R, Stop>,
) -> R {
    NCBI_UNDEFINED.set(false);
    let checked = match int4 {
        None => ncbi(gap_scratch, EVERY_ROW).ok(),
        Some(Stop::Reach(done)) => {
            gap_scratch.copy_int4_cells(&done, n);
            ncbi(
                gap_scratch,
                Rows {
                    reach: EVERY_ROW.reach,
                    from: Some(done),
                },
            )
            .ok()
        }
        Some(Stop::Undefined) => None,
    };
    match checked {
        Some(r) if !Int4Checked::undefined() => r,
        _ => exact(gap_scratch).expect("the 64-bit loops end every call with a result"),
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_util.h:358-364
const FENCE_SENTRY: u8 = 201;

/// No NCBI counterpart: what a scratch keeps of the matrix it last met (`x_prepare_matrix`): a copy
/// to recognise it, the vector kernels' lookup tables (`None` when the kernels cannot use the
/// matrix, a score past their `MAX_M32`, or are not compiled) and, once a scalar port has asked for
/// them, its smallest and largest scores (`XMatrix::bounds`, `dp_fits_int4`).
struct XMatrix {
    matrix: Box<BlastnaMatrix>,
    tables: Option<Box<crate::utils::xdrop_simd::StaticTables>>,
    bounds: Option<MatrixBounds>,
}

impl XMatrix {
    fn of(matrix: &BlastnaMatrix) -> XMatrix {
        let f = |q: u8, s: u8| matrix[q as usize * BLASTNA_SIZE + s as usize];
        let tables = if crate::utils::xdrop_simd::KERNEL_COMPILED {
            crate::utils::xdrop_simd::build_tables(&f, BLASTNA_SIZE)
        } else {
            None
        };
        XMatrix {
            matrix: Box::new(*matrix),
            tables,
            bounds: None,
        }
    }

    /// The matrix's smallest and largest scores (`dp_fits_int4`), made at the first call that asks
    /// for them, a scalar port's, and kept: the vector kernels, which take nearly every call, never
    /// read them, so a search whose calls they all take makes none, as before.
    fn bounds(&mut self) -> MatrixBounds {
        let matrix = &self.matrix;
        *self.bounds.get_or_insert_with(|| MatrixBounds::of(matrix))
    }
}

/// EXPERIMENT: make sure `slot` holds the lookup tables of `matrix` (`XMatrix`).
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3063,3128,3150
/// The SIMD kernel reads its per-letter score rows from tables built once from the same
/// matrix values NCBI reads through `matrix_row`. The tables are copies, cached per
/// scratch while the matrix is unchanged; no score is computed differently. A matrix the kernels
/// cannot use is kept too (with no tables), so that a scratch finds that once, not at every call
/// as it did before, and the scalar ports read its bounds from here (`XMatrix::bounds`).
fn x_prepare_matrix<'a>(slot: &'a mut Option<XMatrix>, matrix: &BlastnaMatrix) -> &'a mut XMatrix {
    if slot
        .as_ref()
        .is_none_or(|cached| cached.matrix.id != matrix.id)
    {
        x_meet_matrix(slot, matrix);
    }
    slot.get_or_insert_with(|| XMatrix::of(matrix))
}

/// No NCBI counterpart: `x_prepare_matrix` where the scratch last met a matrix of another making (or
/// none): one with the same scores (each search makes its own) keeps the tables and takes the new
/// `id`, any other empties `slot`.
#[cold]
#[inline(never)]
fn x_meet_matrix(slot: &mut Option<XMatrix>, matrix: &BlastnaMatrix) {
    match slot {
        Some(cached) if x_same_matrix(&cached.matrix, matrix) => cached.matrix.id = matrix.id,
        _ => *slot = None,
    }
}

/// No NCBI counterpart: whether the cached matrix of `x_prepare_matrix` is `matrix`; it does not
/// change any value NCBI computes.
///
/// `cached == matrix`. On x86-64 and aarch64 the slice comparison is the C library's vector `bcmp`,
/// which is kept. In the WebAssembly build it is wasi-libc's `memcmp`, a loop of one
/// byte at a time, so wasm32 uses `x_same_matrix_fold`.
/// The block scan of the compressed protein tables compares the 256 scaled letters of a table with
/// it on every call (`tblastx/lookup/x_clut_scan_blocks.rs` `XScanList::digits`): on wasm32 `==`
/// took a third of that scan's time, 300 bases x SwissProt.
#[inline]
pub(crate) fn x_same_matrix(
    cached: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
) -> bool {
    #[cfg(target_arch = "wasm32")]
    {
        x_same_matrix_fold(cached, matrix)
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        cached == matrix
    }
}

/// No NCBI counterpart: `cached == matrix` as one pass over the cells: the bits of every pair of
/// cells are XORed and the results ORed, so the test is 0 exactly when every pair is equal. It reads
/// all 256 cells without an early exit, which the compiler turns into simd128 code (16 bytes a step).
#[cfg(any(target_arch = "wasm32", test))]
#[inline]
fn x_same_matrix_fold(
    cached: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
    matrix: &[i32; BLASTNA_SIZE * BLASTNA_SIZE],
) -> bool {
    cached
        .iter()
        .zip(matrix.iter())
        .fold(0i32, |acc, (a, b)| acc | (a ^ b))
        == 0
}

/// Scratch memory mirroring NCBI's BlastGapAlignStruct.
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80
pub struct GapAlignScratch {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3087-3095
    // NCBI keeps its DP memory in `gap_align` and reuses it between calls. The SIMD kernel's
    // rows and its score-table cache are kept in this scratch the same way: reuse only.
    // EXPERIMENT: SIMD X-drop kernel state.
    fast: crate::utils::xdrop_simd::XdropScratch,
    // EXPERIMENT: lookup tables for the matrix last used with this scratch, and its bounds
    // (`XMatrix`).
    x_matrix: Option<XMatrix>,
    dp_mem: Vec<BlastGapDP>,
    // No NCBI counterpart: the cells of the scalar ports' `Int4Checked` and 64-bit instances
    // (`DpScore`), empty until a call runs `dp_wide`; `dp_mem_alloc` counts for all three.
    dp_mem_checked: Vec<BlastGapDP<Int4Checked>>,
    dp_mem_wide: Vec<BlastGapDP<i64>>,
    dp_mem_alloc: usize,
    trace_rows: Vec<Vec<u8>>,
    trace_offsets: Vec<usize>,
    trace_rows_used: usize,
    // No NCBI counterpart: empty vectors that the SIMD kernel's traceback fills with one
    // direction's operations (`x_ops_vec`). `extend_gapped_heuristic_with_traceback_with_scratch`
    // copies the two directions into the HSP's own list and gives them back here. Reuse only.
    x_spare_ops: Vec<Vec<GapEditOp>>,
    // No NCBI counterpart: the rows of the score-only packed-nucleotide kernel
    // (`utils/x_xdrop_ntso.rs`, LOSAT_X_DPNTSO), NCBI's `dp_mem` as bytes. Reuse only.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    x_ntso: crate::utils::x_xdrop_ntso::NtSoRows,
}

impl GapAlignScratch {
    pub fn new() -> Self {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:313-319 (BLAST_GapAlignStructNew)
        let dp_mem_alloc = 1000;
        let dp_mem = vec![
            BlastGapDP {
                best: GAP_MININT,
                best_gap: GAP_MININT
            };
            dp_mem_alloc
        ];

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:448-450 (edit_script/edit_start_offset arrays)
        let trace_rows = Vec::with_capacity(100);
        let trace_offsets = Vec::with_capacity(100);

        Self {
            fast: crate::utils::xdrop_simd::XdropScratch::for_search(),
            x_matrix: None,
            dp_mem,
            dp_mem_checked: Vec::new(),
            dp_mem_wide: Vec::new(),
            dp_mem_alloc,
            trace_rows,
            trace_offsets,
            trace_rows_used: 0,
            x_spare_ops: Vec::new(),
            #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
            x_ntso: crate::utils::x_xdrop_ntso::NtSoRows::new(),
        }
    }

    /// No NCBI counterpart: the SIMD kernel's operations (`fast.ops`) as edit operations, in a
    /// spare vector of this scratch when one is left (`x_spare_ops`), reversed when `reverse`.
    fn x_ops_vec(&mut self, reverse: bool) -> Vec<GapEditOp> {
        let mut edit_ops = self.x_spare_ops.pop().unwrap_or_default();
        edit_ops.clear();
        edit_ops.extend(
            self.fast
                .ops
                .iter()
                .map(|&(op, n)| script_op_to_gap_edit_op(op, n)),
        );
        if reverse {
            edit_ops.reverse();
        }
        edit_ops
    }

    /// No NCBI counterpart: the cells of a run of the `Int4` instance that stopped at its reach
    /// (`done`, `Stop::Reach`) as `Int4Checked`'s cells (`dp_mem_checked`, sized as that run's for a
    /// call of `n` columns): the same values, `MININT` included. The rows after `done` read only
    /// the band, `first_b_index..b_size`; they write every other cell before they read it.
    fn copy_int4_cells(&mut self, done: &RowsDone, n: usize) {
        gap_dp_ensure_cells(&mut self.dp_mem_checked, self.dp_mem_alloc, n);
        let band = done.first_b_index..done.b_size;
        for (cell, narrow) in self.dp_mem_checked[band.clone()]
            .iter_mut()
            .zip(&self.dp_mem[band])
        {
            *cell = BlastGapDP {
                best: Int4Checked::of(narrow.best),
                best_gap: Int4Checked::of(narrow.best_gap),
            };
        }
    }
}

impl Default for GapAlignScratch {
    fn default() -> Self {
        Self::new()
    }
}

// `n` is NCBI's `N`, the letters of the extension's second sequence (the columns of a row).
fn gap_dp_reserve_initial<S: DpScore>(
    score_array: &mut Vec<BlastGapDP<S>>,
    dp_mem_alloc: &mut usize,
    num_extra_cells: usize,
    n: usize,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:797-808 (Blast_SemiGappedAlign dp_mem realloc)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:462-468 (ALIGN_EX dp_mem realloc)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:797-805
    if num_extra_cells > *dp_mem_alloc {
        *dp_mem_alloc = (num_extra_cells + 100).max(*dp_mem_alloc * 2);
    }
    gap_dp_ensure_cells(score_array, *dp_mem_alloc, n);
}

fn gap_dp_reserve_band<S: DpScore>(
    score_array: &mut Vec<BlastGapDP<S>>,
    dp_mem_alloc: &mut usize,
    last_b_index: usize,
    num_extra_cells: usize,
    n: usize,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:923-931 (Blast_SemiGappedAlign dynamic realloc)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:641-648 (ALIGN_EX dynamic realloc)
    if last_b_index + num_extra_cells + 3 >= *dp_mem_alloc {
        *dp_mem_alloc = (last_b_index + num_extra_cells + 100).max(*dp_mem_alloc * 2);
        // `n` is fixed within one extension, so `score_array` already holds as many cells as the
        // smaller of the old `dp_mem_alloc` and one more than `n`, and grows only with the count.
        gap_dp_ensure_cells(score_array, *dp_mem_alloc, n);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:655-675 (ALIGN_EX; the same
// at 3223-3241 in s_BlastAlignPackedNucl)
// The DP writes a cell before it reads it and never addresses a cell past `N`, so of NCBI's
// `malloc`/`realloc` block of `dp_mem_alloc` cells only the first (the smaller of `dp_mem_alloc`
// and one more than `N`) are ever touched. `score_array` holds those cells and grows when a later
// extension has a longer `N`; `dp_mem_alloc` keeps NCBI's count, which decides the bounds. A large
// `-xdrop_gap_final` (`num_extra_cells = x_dropoff / gap_extend + 3`) had filled gigabytes of cells
// that are never read, as BLASTP's kernels did before (`blastp::gapalign::gap_dp_ensure_cells`).
fn gap_dp_ensure_cells<S: DpScore>(
    score_array: &mut Vec<BlastGapDP<S>>,
    dp_mem_alloc: usize,
    n: usize,
) {
    let cells = dp_mem_alloc.min(n.saturating_add(1));
    if score_array.len() < cells {
        score_array.resize(
            cells,
            BlastGapDP {
                best: S::MININT,
                best_gap: S::MININT,
            },
        );
    }
}

fn gap_reset_traceback_state(trace_rows_used: &mut usize) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:128-139 (s_GapPurgeState)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:438-439 (ALIGN_EX calls s_GapPurgeState)
    *trace_rows_used = 0;
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-696
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:531-533,635,656-663,666-669
/// The script byte that NCBI's traceback walk reads at (`a_index`, `b_index`),
/// `edit_script[a_index][b_index - edit_start_offset[a_index]]`. NCBI's row `a_index >= 1` counts
/// `K + 1` bytes of its state array (`K = MAX(b_index, b_size) - orig_b_index`) and writes the
/// first `K` of them; LOSAT's row holds the `K + 1` (`used_cells`), the last one from its own fill.
/// No NCBI counterpart: on `Int4Checked`, and on the `i32` instance in a call whose walk is
/// `checked` (`Reach::walk_checked`: its X-drop lets NCBI's `MININT` pass), a cell outside the rows
/// the DP recorded, and the last cell of a row from row 1 on, give `None` and mark the run
/// undefined (`DpScore::note_undefined`): NCBI's walk reads there a byte that its loops did not
/// write in this extension (memory left from earlier work, or outside its rows), and `dp_wide`
/// drops the run's result. In the `i32` instance's other calls the walk reads no such cell
/// (`dp_fits_int4`'s argument (c)), and the `i64` instance keeps no cell derived from its minus
/// infinity, so the same argument holds for it: for them a cell outside the rows panics, a check of
/// that argument. (Row 0's cells past its written ones are never read: row 1's loop ends before
/// them, and its band cells there step left.)
fn gap_trace_script<S: DpScore>(
    trace_rows: &[Vec<u8>],
    trace_offsets: &[usize],
    used_rows: usize,
    a_index: usize,
    b_index: usize,
    checked: bool,
) -> Option<u8> {
    let cell = if a_index < used_rows {
        let row = &trace_rows[a_index];
        match b_index.checked_sub(trace_offsets[a_index]) {
            // `K`, which NCBI counts and does not write (false for the `i64` instance and the
            // `i32` instance's unchecked walks)
            Some(b_rel) if a_index > 0 && b_rel + 1 == row.len() && S::note_undefined(checked) => {
                None
            }
            Some(b_rel) => row.get(b_rel).copied(),
            None => None,
        }
    } else {
        None
    };
    if cell.is_none() && !S::note_undefined(checked) {
        panic!("traceback cell out of range: row {a_index} of {used_rows} rows, column {b_index}");
    }
    cell
}

fn gap_alloc_trace_row<'a>(
    trace_rows: &'a mut Vec<Vec<u8>>,
    trace_offsets: &mut Vec<usize>,
    trace_rows_used: &mut usize,
    row_capacity: usize,
    start_offset: usize,
) -> &'a mut Vec<u8> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:70-115 (s_GapGetState)
    let row_index = *trace_rows_used;
    *trace_rows_used += 1;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:75-77
    let row_capacity_slack = row_capacity.saturating_add(row_capacity / 3);

    if row_index < trace_offsets.len() {
        trace_offsets[row_index] = start_offset;
    } else {
        trace_offsets.push(start_offset);
    }

    if row_index < trace_rows.len() {
        let row = &mut trace_rows[row_index];
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:75-84
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:132-136
        // s_GapPurgeState intentionally does not clear the traceback bytes.
        // Preserve reused row contents so cells not overwritten in the current
        // ALIGN_EX pass retain NCBI's state-array reuse behavior.
        if row.capacity() < row_capacity_slack {
            row.reserve(row_capacity_slack.saturating_sub(row.capacity()));
        }
        if row.len() < row_capacity {
            row.resize(row_capacity, 0);
        }
        row
    } else {
        let mut row: Vec<u8> = Vec::with_capacity(row_capacity_slack);
        if row_capacity > 0 {
            row.resize(row_capacity, 0);
        }
        trace_rows.push(row);
        trace_rows.last_mut().unwrap()
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/gapinfo.h:45-54
#[inline(always)]
fn script_op_to_gap_edit_op(op_type: u8, count: u32) -> GapEditOp {
    if op_type == SCRIPT_GAP_IN_A {
        GapEditOp::Del(count)
    } else if op_type == SCRIPT_GAP_IN_B {
        GapEditOp::Ins(count)
    } else {
        GapEditOp::Sub(count)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/gapinfo.c:174-185
#[inline(always)]
fn gap_edit_ops_add(ops: &mut Vec<GapEditOp>, op_type: u8, count: u32) {
    if count == 0 {
        return;
    }
    let op_type = op_type & SCRIPT_OP_MASK;
    if let Some(last) = ops.last_mut() {
        match (last, op_type) {
            (GapEditOp::Sub(n), x) if x == SCRIPT_SUB => {
                *n += count;
                return;
            }
            (GapEditOp::Del(n), x) if x == SCRIPT_GAP_IN_A => {
                *n += count;
                return;
            }
            (GapEditOp::Ins(n), x) if x == SCRIPT_GAP_IN_B => {
                *n += count;
                return;
            }
            _ => {}
        }
    }
    ops.push(script_op_to_gap_edit_op(op_type, count));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2498-2501
#[inline(always)]
fn same_gap_edit_op_type(a: GapEditOp, b: GapEditOp) -> bool {
    matches!(
        (a, b),
        (GapEditOp::Sub(_), GapEditOp::Sub(_))
            | (GapEditOp::Del(_), GapEditOp::Del(_))
            | (GapEditOp::Ins(_), GapEditOp::Ins(_))
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2520-2521
#[inline(always)]
fn add_gap_edit_op_count(op: &mut GapEditOp, count: u32) {
    match op {
        GapEditOp::Sub(n) | GapEditOp::Del(n) | GapEditOp::Ins(n) => *n += count,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2494-2534
// Diagnostic-only formatter for comparing LOSAT traceback operation runs with
// NCBI's GapEditScript op_type/num arrays.
fn format_gap_edit_ops_for_trace(ops: &[GapEditOp]) -> String {
    if ops.is_empty() {
        return "[]".to_string();
    }

    let mut out = String::with_capacity(ops.len().saturating_mul(8).saturating_add(2));
    out.push('[');
    for (idx, op) in ops.iter().enumerate() {
        if idx > 0 {
            out.push(',');
        }
        match *op {
            GapEditOp::Sub(n) => {
                out.push('S');
                out.push_str(&n.to_string());
            }
            GapEditOp::Del(n) => {
                out.push('D');
                out.push_str(&n.to_string());
            }
            GapEditOp::Ins(n) => {
                out.push('I');
                out.push_str(&n.to_string());
            }
        }
    }
    out.push(']');
    out
}

/// Select a gapped-start seed within an HSP using a sliding window score.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3248-3305 BlastGetOffsetsForGappedAlignment
pub fn blast_get_offsets_for_gapped_alignment(
    q_seq: &[u8],
    s_seq: &[u8],
    q_start: usize,
    q_end: usize,
    s_start: usize,
    s_end: usize,
    score_matrix: &BlastnaMatrix,
) -> Option<(usize, usize)> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3254-3257
    let q_length = q_end.saturating_sub(q_start);
    let s_length = s_end.saturating_sub(s_start);

    if q_length == 0 || s_length == 0 {
        return None;
    }

    if q_end > q_seq.len() || s_end > s_seq.len() {
        return None;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3259-3263
    if q_length <= HSP_MAX_WINDOW {
        let mid = q_start + q_length / 2;
        return Some((mid, s_start + q_length / 2));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3265-3278
    let mut score: i32 = 0;
    let mut q_idx = q_start;
    let mut s_idx = s_start;
    for _ in 0..HSP_MAX_WINDOW {
        let q_code = q_seq[q_idx] as usize;
        let s_code = s_seq[s_idx] as usize;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3270-3273 (matrix-based scoring)
        score += score_matrix[q_code * BLASTNA_SIZE + s_code];
        q_idx += 1;
        s_idx += 1;
    }

    let mut max_score = score;
    let mut max_offset = q_start + HSP_MAX_WINDOW - 1;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3278
    let hsp_end = q_start + q_length.min(s_length);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3279-3292
    let mut index = q_start + HSP_MAX_WINDOW;
    while index < hsp_end {
        let q_leave = q_seq[q_idx - HSP_MAX_WINDOW] as usize;
        let s_leave = s_seq[s_idx - HSP_MAX_WINDOW] as usize;
        let q_enter = q_seq[q_idx] as usize;
        let s_enter = s_seq[s_idx] as usize;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3280-3286 (matrix-based window update)
        score -= score_matrix[q_leave * BLASTNA_SIZE + s_leave];
        score += score_matrix[q_enter * BLASTNA_SIZE + s_enter];

        if score > max_score {
            max_score = score;
            max_offset = index;
        }

        q_idx += 1;
        s_idx += 1;
        index += 1;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3294-3299
    if max_score > 0 {
        let q_retval = max_offset;
        let s_retval = (max_offset - q_start) + s_start;
        return Some((q_retval, s_retval));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3300-3317
    score = 0;
    q_idx = q_end - HSP_MAX_WINDOW;
    s_idx = s_end - HSP_MAX_WINDOW;
    for _ in (q_end - HSP_MAX_WINDOW)..q_end {
        let q_code = q_seq[q_idx] as usize;
        let s_code = s_seq[s_idx] as usize;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3304-3310 (matrix-based scoring)
        score += score_matrix[q_code * BLASTNA_SIZE + s_code];
        q_idx += 1;
        s_idx += 1;
    }

    if score > 0 {
        let q_retval = q_end - HSP_MAX_WINDOW / 2;
        let s_retval = s_end - HSP_MAX_WINDOW / 2;
        return Some((q_retval, s_retval));
    }

    None
}

/// Refine a gapped-start seed for nucleotide alignments based on identity runs.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3323-3389 BlastGetStartForGappedAlignmentNucl
///
/// The query offsets are NCBI's `Int4` offsets in the context `query` (its `query` pointer,
/// `ContextQuery`), and so is the query start returned: for an HSP outside its context the runs
/// read the concatenated query there (`q = query + q_start`), and only the backward run stops at
/// the context's first letter (`q-query >= 0`). The reads below are at places in
/// `query.buf` (`q`), NCBI's offsets plus `base`.
#[allow(clippy::too_many_arguments)]
pub fn blast_get_start_for_gapped_alignment_nucl(
    query: super::ContextQuery<'_>,
    s_seq: &[u8],
    q_offset: i32,
    q_end: i32,
    s_offset: usize,
    s_end: usize,
    q_gapped_start: i32,
    s_gapped_start: usize,
) -> (i32, usize) {
    let q_seq = query.buf;
    let base = query.start as i32;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3323-3389
    // Valid HSP coordinates are expected here, as in NCBI. Guard invalid
    // starts only to satisfy Rust bounds requirements.
    if (base + q_gapped_start) as usize >= q_seq.len() || s_gapped_start >= s_seq.len() {
        return (q_gapped_start, s_gapped_start);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3327-3332
    // `offset` is an Int4 and is negative when a gapped start lies left of the
    // HSP start; the arithmetic below is Int4 as in C.
    let mut hsp_max_ident_run: i32 = 10;
    let offset: i32 = (s_gapped_start as i32 - s_offset as i32).min(q_gapped_start - q_offset);

    let mut q_start = (base + q_gapped_start) as usize;
    let mut s_start = s_gapped_start;
    let mut score: i32 = -1;
    let q_len = (base + q_end) as usize;

    // NCBI walks both identity runs on the query bound only: the subject buffer
    // of the traceback has a sentinel byte at each end, which differs from every
    // base, so a run also stops at either end of the subject. `s_seq` has no
    // sentinels here, so the subject ends are explicit bounds.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:342,457
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:353-358
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1219-1225
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:121
    while q_start < q_len && s_start < s_seq.len() && q_seq[q_start] == s_seq[s_start] {
        score += 1;
        if score > hsp_max_ident_run {
            return (q_gapped_start, s_gapped_start);
        }
        q_start += 1;
        s_start += 1;
    }

    // The backward run starts only from the context (`q-query >= 0`) and stops at its first
    // letter (`base`).
    q_start = (base + q_gapped_start) as usize;
    s_start = s_gapped_start;
    while q_start >= base as usize {
        if q_seq[q_start] != s_seq[s_start] {
            break;
        }
        score += 1;
        if score > hsp_max_ident_run {
            return (q_gapped_start, s_gapped_start);
        }
        if q_start == base as usize || s_start == 0 {
            break;
        }
        q_start -= 1;
        s_start -= 1;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3350-3361
    hsp_max_ident_run = (f64::from(hsp_max_ident_run) * 1.5) as i32;
    let q_start: i32 = q_gapped_start - offset;
    let s_start: i32 = s_gapped_start as i32 - offset;
    let q_len: i32 = (s_end as i32 - s_start).min(q_end - q_start);

    // The loop reads query[q_start .. q_start + q_len) and the same number of
    // subject bases from s_start; HSP coordinates keep them inside the
    // sequences, as in NCBI. Guard the reads only to satisfy Rust bounds.
    if q_len > 0
        && (base + q_start < 0
            || s_start < 0
            || (base + q_start + q_len) as usize > q_seq.len()
            || (s_start + q_len) as usize > s_seq.len())
    {
        return (q_gapped_start, s_gapped_start);
    }

    let mut max_score: i32 = 0;
    let mut max_offset: i32 = q_start;
    score = 0;
    let mut match_run = false;
    let mut prev_match = false;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3362-3389
    let mut index: i32 = q_start;
    while index < q_start + q_len {
        let q_idx = (base + index) as usize;
        let s_idx = (s_start + (index - q_start)) as usize;
        match_run = q_seq[q_idx] == s_seq[s_idx];
        if match_run != prev_match {
            prev_match = match_run;
            if match_run {
                score = 1;
            } else if score > max_score {
                max_score = score;
                max_offset = index - score / 2;
            }
        } else if match_run {
            score += 1;
            if score > hsp_max_ident_run {
                max_offset = index - hsp_max_ident_run / 2;
                return (max_offset, (max_offset + s_start - q_start) as usize);
            }
        }
        index += 1;
    }

    if match_run && score > max_score {
        max_score = score;
        max_offset = index - score / 2;
    }

    if max_score > 0 {
        return (max_offset, (max_offset + s_start - q_start) as usize);
    }

    (q_gapped_start, s_gapped_start)
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80 (BlastGapAlignStruct reuse)
pub fn extend_gapped_heuristic_with_scratch(
    q_seq: &[u8],
    s_seq: &[u8],
    s_len: usize,
    qs: usize,
    ss: usize,
    len: usize,
    reward: i32,
    penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    gap_scratch: &mut GapAlignScratch,
    use_dp: bool, // If true, use DP-based extension (for blastn task); if false, use greedy (for megablast)
) -> (
    usize,
    usize,
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    usize,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2957-2960 (query/subject lengths)
    let subject_len = if use_dp { s_len } else { s_seq.len() };

    // Bounds validation: ensure seed coordinates are valid
    if qs >= q_seq.len() || ss >= subject_len {
        return (qs, qs, ss, ss, 0, 0, 0, 0, 0, 0);
    }

    if use_dp {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2953-3016 (s_BlastDynProgNtGappedAlignment)
        let offset_adjustment = COMPRESSION_RATIO - (ss % COMPRESSION_RATIO);
        let mut q_length = qs + offset_adjustment;
        let mut s_length = ss + offset_adjustment;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2978-2984 (prevent start past end)
        if q_length > q_seq.len() || s_length > subject_len {
            q_length = q_length.saturating_sub(COMPRESSION_RATIO);
            s_length = s_length.saturating_sub(COMPRESSION_RATIO);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2986-2993 (left extension, packed subject)
        let (left_q_consumed, left_s_consumed, left_score, left_dp_cells) =
            blast_align_packed_nucl_with_scratch(
                q_seq,
                s_seq,
                q_length,
                s_length,
                0,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                true,
                0,
                gap_scratch,
            );

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2995-3007 (right extension)
        let (right_q_consumed, right_s_consumed, right_score, right_dp_cells) =
            if q_length < q_seq.len() && s_length < subject_len {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2999-3003
                let query_offset = q_length as isize - 1;
                let subject_byte_offset = ((s_length + 3) / COMPRESSION_RATIO) as isize - 1;
                blast_align_packed_nucl_with_scratch(
                    q_seq,
                    s_seq,
                    q_seq.len().saturating_sub(q_length),
                    subject_len.saturating_sub(s_length),
                    query_offset,
                    score_matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    false,
                    subject_byte_offset,
                    gap_scratch,
                )
            } else {
                (0, 0, 0, 0)
            };

        let final_q_start = q_length.saturating_sub(left_q_consumed);
        let final_s_start = s_length.saturating_sub(left_s_consumed);
        let final_q_end = if q_length < q_seq.len() && s_length < subject_len {
            q_length + right_q_consumed
        } else {
            q_length
        };
        let final_s_end = if q_length < q_seq.len() && s_length < subject_len {
            s_length + right_s_consumed
        } else {
            s_length
        };

        // No NCBI counterpart: debug print (LOSAT_DEBUG_COORDS, read once);
        // it does not change any value NCBI computes.
        if crate::utils::xenv::debug_coords_is_ok() {
            crate::report::ostream::diag_line!("[COORDS] dp_start: qs={}, ss={}", qs, ss);
            crate::report::ostream::diag_line!(
                "[COORDS] dp_left: q_consumed={}, s_consumed={}",
                left_q_consumed,
                left_s_consumed
            );
            crate::report::ostream::diag_line!(
                "[COORDS] dp_right: q_consumed={}, s_consumed={}",
                right_q_consumed,
                right_s_consumed
            );
            crate::report::ostream::diag_line!(
                "[COORDS] dp_final: q={}-{}, s={}-{}",
                final_q_start,
                final_q_end,
                final_s_start,
                final_s_end
            );
        }

        return (
            final_q_start,
            final_q_end,
            final_s_start,
            final_s_end,
            alignment_score(i64::from(left_score) + i64::from(right_score)),
            0,
            0,
            0,
            0,
            left_dp_cells + right_dp_cells,
        );
    }

    // Clamp len to available sequence length
    let len = len.min(q_seq.len() - qs).min(subject_len - ss);
    if len == 0 {
        return (qs, qs, ss, ss, 0, 0, 0, 0, 0, 0);
    }

    // NCBI BLAST uses different extension algorithms based on task:
    // - megablast: greedy alignment (fast, good for high-identity sequences)
    // - blastn: DP-based alignment (slower, but handles divergent sequences better)
    // This follows NCBI BLAST's approach where blastn uses eDynProgScoreOnly
    // and megablast uses eGreedyScoreOnly.

    let seed_len = len;

    // First, extend to the right from the seed (start point excluded).
    let right_q_start = qs + seed_len;
    let right_s_start = ss + seed_len;
    let right_suffix_q = q_seq.get(right_q_start..).unwrap_or(&[]);
    let right_suffix_s = s_seq.get(right_s_start..).unwrap_or(&[]);

    // Greedy extension for megablast task (faster for high-identity sequences)
    let (
        right_q_consumed,
        right_s_consumed,
        right_score,
        right_matches,
        right_mismatches,
        right_gaps,
        right_gap_letters,
    ) = greedy_align_one_direction(
        right_suffix_q,
        right_suffix_s,
        reward,
        penalty,
        gap_open,
        gap_extend,
        x_drop,
    );

    // Then extend to the left from the seed
    let left_q_len = qs;
    let left_s_len = ss;
    let (
        left_q_consumed,
        left_s_consumed,
        left_score,
        left_matches,
        left_mismatches,
        left_gaps,
        left_gap_letters,
    ) = greedy_align_one_direction_ex(
        q_seq, s_seq, left_q_len, left_s_len, reward, penalty, gap_open, gap_extend, x_drop,
        true, // reverse = true for left extension
    );

    let mut seed_score = 0;
    let mut seed_matches = 0;
    let mut seed_mismatches = 0;
    for k in 0..seed_len {
        if q_seq[qs + k] == s_seq[ss + k] {
            seed_score += reward;
            seed_matches += 1;
        } else {
            seed_score += penalty;
            seed_mismatches += 1;
        }
    }

    let total_score =
        alignment_score(i64::from(left_score) + i64::from(seed_score) + i64::from(right_score));
    let total_matches = left_matches + seed_matches + right_matches;
    let total_mismatches = left_mismatches + seed_mismatches + right_mismatches;
    let total_gaps = left_gaps + right_gaps;
    let total_gap_letters = left_gap_letters + right_gap_letters;

    let final_q_start = qs.saturating_sub(left_q_consumed);
    let final_q_end = qs + seed_len + right_q_consumed;
    let final_s_start = ss.saturating_sub(left_s_consumed);
    let final_s_end = ss + seed_len + right_s_consumed;

    // No NCBI counterpart: debug print (LOSAT_DEBUG_COORDS, read once);
    // it does not change any value NCBI computes.
    if crate::utils::xenv::debug_coords_is_ok() {
        crate::report::ostream::diag_line!("[COORDS] seed: qs={}, ss={}, len={}", qs, ss, seed_len);
        crate::report::ostream::diag_line!(
            "[COORDS] left: q_consumed={}, s_consumed={}",
            left_q_consumed,
            left_s_consumed
        );
        crate::report::ostream::diag_line!(
            "[COORDS] right: q_consumed={}, s_consumed={}",
            right_q_consumed,
            right_s_consumed
        );
        crate::report::ostream::diag_line!(
            "[COORDS] final: q={}-{}, s={}-{}",
            final_q_start,
            final_q_end,
            final_s_start,
            final_s_end
        );
    }

    (
        final_q_start,
        final_q_end,
        final_s_start,
        final_s_end,
        total_score,
        total_matches,
        total_mismatches,
        total_gaps,
        total_gap_letters,
        0,
    )
}

/// Score-only gapped extension for packed nucleotide subjects.
///
/// This mirrors NCBI BLAST's s_BlastAlignPackedNucl implementation.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3033-3194
fn blast_align_packed_nucl_with_scratch(
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    reverse_sequence: bool,
    subject_byte_offset: isize,
    gap_scratch: &mut GapAlignScratch,
) -> (usize, usize, i32, usize) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3146-3196
    // Dispatch point of the SIMD X-drop (score only, packed subject,
    // s_BlastAlignPackedNucl). `blast_align_packed_nucl_scalar` below ports this loop. The
    // SIMD kernel runs the same recurrence on 16 (8-bit), 8 (16-bit) or 4 (32-bit) cells of a
    // row at a time. Its argument (head of `utils/xdrop_simd.rs`) is that only cells below the
    // X-drop cutoff can differ from the scalar loop, and those cells are never read. A call
    // that does not fit the lanes returns None and runs the scalar path, in `Int4` or, for a
    // call past `dp_fits_int4` or its reach, on NCBI's values with each sum checked against `Int4`
    // and, where NCBI's run is not defined, in 64 bits, whose values the kernel's lanes hold
    // exactly where it runs.
    // The xstats counters only count work.
    // No NCBI counterpart (LOSAT_X_DPNTSO): the score-only kernel of this loop alone
    // (`utils/x_xdrop_ntso.rs`): the blocks of the 8-bit kernel below without its per-call
    // and per-row setup. A call it cannot hold (`holds` is false, or None) runs the dispatch
    // below. `holds` comes first: some gap costs refuse every call of a search.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if crate::utils::x_xdrop_ntso::holds(gap_open, gap_extend, x_drop, score_matrix[0])
        && query_len != 0
        && subject_len != 0
    {
        let level = crate::utils::x_xdrop_ntso::level();
        if level != 0 {
            let got = crate::utils::x_xdrop_ntso::align(
                &mut gap_scratch.x_ntso,
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                reverse_sequence,
                subject_byte_offset,
                level,
            );
            if crate::utils::xstats::on() {
                crate::utils::x_xdrop_ntso::x_count(got.is_some());
            }
            if let Some((b_offset, a_offset, score, cells)) = got {
                crate::utils::xstats::add(&crate::utils::xstats::DP_FAST_CALLS, 1);
                crate::utils::xstats::add(&crate::utils::xstats::NT_SO_CELLS, cells);
                return (b_offset, a_offset, score, cells as usize);
            }
        }
    }
    // No NCBI counterpart: the SIMD kernel in place of the scalar loop.
    if crate::utils::xdrop_simd::KERNEL_COMPILED && query_len != 0 && subject_len != 0 {
        use crate::utils::xdrop_simd::{xdrop_align, ColSeq, RowSeq, Scores};
        // Rows are the packed subject bases, columns the query letters.
        let rows = if reverse_sequence {
            RowSeq::PackedRev {
                data: subject_packed,
                len: subject_len,
            }
        } else {
            RowSeq::PackedFwd {
                data: subject_packed,
                byte_offset: subject_byte_offset,
            }
        };
        let cols = if reverse_sequence {
            ColSeq {
                data: query,
                base: query_offset + query_len as isize - 1,
                step: -1,
                zero_from: usize::MAX,
            }
        } else {
            ColSeq {
                data: query,
                base: query_offset + 1,
                step: 1,
                zero_from: usize::MAX,
            }
        };
        let scores = match x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix)
            .tables
            .as_deref()
        {
            Some(t) => Scores::Tables { t, n: BLASTNA_SIZE },
            None => Scores::Flat {
                data: &score_matrix[..],
                n: BLASTNA_SIZE,
            },
        };
        if let Some(r) = xdrop_align(
            &rows,
            &cols,
            &scores,
            subject_len,
            query_len,
            gap_open,
            gap_extend,
            x_drop,
            false,
            false,
            &mut gap_scratch.fast,
        ) {
            let out = (r.b_offset, r.a_offset, r.score, r.cells as usize);
            crate::utils::xstats::add(&crate::utils::xstats::DP_FAST_CALLS, 1);
            crate::utils::xstats::add(&crate::utils::xstats::NT_SO_CELLS, r.cells);
            return out;
        }
        crate::utils::xstats::add(&crate::utils::xstats::DP_FALLBACK_CALLS, 1);
    }
    blast_align_packed_nucl_scalar(
        query,
        subject_packed,
        query_len,
        subject_len,
        query_offset,
        score_matrix,
        gap_open,
        gap_extend,
        x_drop,
        reverse_sequence,
        subject_byte_offset,
        gap_scratch,
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3033-3194
/// The scalar port of s_BlastAlignPackedNucl, for the calls the SIMD kernel declines: in NCBI's
/// `Int4` for the calls that pass `dp_fits_int4` (rows: the subject's `subject_len` bases,
/// columns: the query's `query_len` letters) while their best score stays in its reach, as before,
/// and otherwise through `dp_wide` (from the row where the `Int4` rows stopped, where they did;
/// PD-LOSAT-NCBI-DEFECTS exception #2251, `DpScore`).
/// No NCBI counterpart: never inlined. The vector kernels take nearly every call, and their
/// callers keep the small code they need around the kernel call (inlined, this port's
/// instances made them spill registers on that path).
#[inline(never)]
fn blast_align_packed_nucl_scalar(
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    reverse_sequence: bool,
    subject_byte_offset: isize,
    gap_scratch: &mut GapAlignScratch,
) -> (usize, usize, i32, usize) {
    let bounds = x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix).bounds();
    // the letters the call is given (every letter its rows can read; the X-drop ends them earlier):
    // column `b` (0 to `query_len`) reads `query[query_offset + 1 + b]` forward and
    // `query[query_offset + query_len - 1 - b]` reversed (code 0 outside `query`); the packed
    // subject's bases are 0 to 3
    let span = query_len as isize;
    let read = if reverse_sequence {
        letters_at(query, query_offset - 1, query_offset + span - 1)
    } else {
        letters_at(query, query_offset + 1, query_offset + span + 1)
    };
    let int4 = match dp_fits_int4(
        gap_open,
        gap_extend,
        x_drop,
        bounds,
        subject_len,
        query_len,
        [read, &[]],
    ) {
        Some(reach) => match blast_align_packed_nucl_scalar_as::<i32>(
            query,
            subject_packed,
            query_len,
            subject_len,
            query_offset,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            reverse_sequence,
            subject_byte_offset,
            Rows { reach, from: None },
            gap_scratch,
        ) {
            Ok(r) => return r,
            Err(stop) => Some(stop),
        },
        None => None,
    };
    dp_wide(
        gap_scratch,
        int4,
        query_len,
        |sc, rows| {
            blast_align_packed_nucl_scalar_as::<Int4Checked>(
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                reverse_sequence,
                subject_byte_offset,
                rows,
                sc,
            )
        },
        |sc| {
            blast_align_packed_nucl_scalar_as::<i64>(
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                reverse_sequence,
                subject_byte_offset,
                EVERY_ROW,
                sc,
            )
        },
    )
}

fn blast_align_packed_nucl_scalar_as<S: DpScore>(
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    reverse_sequence: bool,
    subject_byte_offset: isize,
    rows: Rows,
    gap_scratch: &mut GapAlignScratch,
) -> Result<(usize, usize, i32, usize), Stop> {
    // No NCBI counterpart: the gap costs and the X-drop in the instance's type (`DpScore`).
    let (gap_open, gap_extend, x_drop) = (S::of(gap_open), S::of(gap_extend), S::of(x_drop));
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3063-3074
    let gap_open_extend = gap_open + gap_extend;
    let mut x_dropoff = x_drop;
    if x_dropoff < gap_open_extend {
        x_dropoff = gap_open_extend;
    }

    if query_len == 0 || subject_len == 0 {
        return Ok((0, 0, 0, 0));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3082-3085
    let num_extra_cells = if gap_extend > S::ZERO {
        S::extra_cells(gap_open, gap_extend, x_drop)
    } else {
        query_len + 3
    };

    let dp_mem_alloc = &mut gap_scratch.dp_mem_alloc;
    let score_array = S::cells(
        &mut gap_scratch.dp_mem,
        &mut gap_scratch.dp_mem_checked,
        &mut gap_scratch.dp_mem_wide,
    );

    let start = match rows.from {
        // No NCBI counterpart: the rows that a run of the `Int4` instance ran before it stopped at
        // its reach, whose cells `dp_wide` gave this instance (`Stop::Reach`)
        Some(done) => done,
        None => {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3087-3093 (dp_mem realloc)
            gap_dp_reserve_initial(score_array, dp_mem_alloc, num_extra_cells, query_len);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3095-3105 (row 0 init)
            let mut score = -gap_open_extend;
            score_array[0].best = S::ZERO;
            score_array[0].best_gap = -gap_open_extend;

            let mut b_size = 1usize;
            for i in 1..=query_len {
                if score < -x_dropoff {
                    break;
                }
                score_array[i].best = score;
                score_array[i].best_gap = score - gap_open_extend;
                score -= gap_extend;
                b_size = i + 1;
            }
            RowsDone {
                a_index: 0,
                best_score: 0,
                a_offset: 0,
                b_offset: 0,
                first_b_index: 0,
                b_size,
                dp_cells: 0,
                edit_script_num_rows: 0,
            }
        }
    };

    let mut best_score = S::of(start.best_score);
    let mut a_offset = start.a_offset;
    let mut b_offset = start.b_offset;
    let mut first_b_index = start.first_b_index;
    let mut b_size = start.b_size;
    let b_increment: isize = if reverse_sequence { -1 } else { 1 };

    let mut dp_cells = start.dp_cells;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3120-3185
    // No NCBI counterpart: NCBI's row loop, its rows in runs over which every value stays in `Int4`
    // (`DpScore::rows_in_reach`; one run of every row but where the best score could come within
    // the largest score of 2^31), and `wrapped`, whether NCBI's X-drop difference left `Int4`
    // (`DpScore::below_best`).
    let mut a_index = start.a_index;
    let mut last_row = a_index;
    let mut wrapped = false;
    loop {
        if a_index == last_row {
            if a_index == subject_len {
                break;
            }
            last_row = match S::rows_in_reach(best_score, rows.reach, a_index + 1, subject_len) {
                Some(last) => last,
                None => {
                    return Err(Stop::Reach(RowsDone {
                        a_index,
                        best_score: best_score.score(),
                        a_offset,
                        b_offset,
                        first_b_index,
                        b_size,
                        dp_cells,
                        edit_script_num_rows: 0,
                    }))
                }
            };
        }
        a_index += 1;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3125-3134 (packed subject base)
        let a_base_pair = if reverse_sequence {
            let byte_index = (subject_len - a_index) / COMPRESSION_RATIO;
            let shift = (a_index - 1) % COMPRESSION_RATIO;
            let byte = subject_packed.get(byte_index).copied().unwrap_or(0);
            (byte >> (2 * shift)) & 0x03
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3130-3133
            // `subject_byte_offset` is the already-shifted A pointer base from
            // blast_gapalign.c:2999-3000, so the `A[1 + ...]` index must be
            // applied relative to that base.
            let byte_index = subject_byte_offset + 1 + ((a_index - 1) / COMPRESSION_RATIO) as isize;
            let shift = 3 - ((a_index - 1) % COMPRESSION_RATIO);
            let byte = if byte_index >= 0 {
                subject_packed
                    .get(byte_index as usize)
                    .copied()
                    .unwrap_or(0)
            } else {
                0
            };
            (byte >> (2 * shift)) & 0x03
        };

        let row = (a_base_pair as usize) * BLASTNA_SIZE;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3136-3140 (b_ptr init)
        let mut b_ptr_index: isize = if reverse_sequence {
            (query_len - first_b_index) as isize
        } else {
            first_b_index as isize
        };

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3141-3144
        let mut score_val = S::MININT;
        let mut score_gap_row = S::MININT;
        let mut last_b_index = first_b_index;

        // No NCBI counterpart: LOSAT_X_STATS work counter (xstats feature); it does not change
        // any value NCBI computes.
        crate::utils::xstats::add(&crate::utils::xstats::NT_SO_ROWS, 1);
        crate::utils::xstats::add(
            &crate::utils::xstats::NT_SO_CELLS,
            (b_size - first_b_index) as u64,
        );
        #[expect(
            clippy::mut_range_bound,
            reason = "NCBI's loop reads its start once and moves first_b_index past a first column that fails X-drop (blast_gapalign.c:3146,3170-3171)"
        )]
        for b_index in first_b_index..b_size {
            b_ptr_index += b_increment;
            let q_idx = query_offset + b_ptr_index;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:121
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1248-1257
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1122-1127
            // Past the query's ends (column `N`) NCBI reads its buffer's sentinel letter 15, whose
            // scores are half of `INT4_MIN`, where this port reads code 0: that column's
            // `next_score` is never used, so no value of the alignment depends on it.
            let q_code = if q_idx >= 0 {
                query.get(q_idx as usize).copied().unwrap_or(0) as usize
            } else {
                0usize
            };
            let score_gap_col = score_array[b_index].best_gap;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3150
            let next_score = score_array[b_index].best + S::of(score_matrix[row + q_code]);

            if score_val < score_gap_col {
                score_val = score_gap_col;
            }
            if score_val < score_gap_row {
                score_val = score_gap_row;
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3157-3181
            let below_best = S::below_best(best_score, score_val);
            if below_best > x_dropoff {
                if b_index == first_b_index {
                    first_b_index += 1;
                } else {
                    score_array[b_index].best = S::MININT;
                }
            } else {
                last_b_index = b_index;
                // NCBI's `score > best_score`, read on the difference (below 0). No NCBI
                // counterpart: below 0 with a score not above the best score is NCBI's difference
                // past `Int4`, wrapped (`DpScore::below_best`), and ends the run.
                if below_best < S::ZERO {
                    if score_val <= best_score {
                        wrapped = true;
                        break;
                    }
                    best_score = score_val;
                    a_offset = a_index;
                    b_offset = b_index;
                }

                score_gap_row -= gap_extend;
                let score_gap_col_ext = score_gap_col - gap_extend;
                // NCBI's `score - gap_open_extend` of the column gap and of the row gap, formed
                // once (one checked operation on `Int4Checked`)
                let open_gap = score_val - gap_open_extend;
                score_array[b_index].best_gap = open_gap.max(score_gap_col_ext);

                score_gap_row = open_gap.max(score_gap_row);

                score_array[b_index].best = score_val;
            }

            score_val = next_score;
            dp_cells += 1;
        }

        // No NCBI counterpart: a run in which NCBI's X-drop difference left `Int4`, or a run on
        // `Int4Checked` that met a sum past `Int4`, ends here; its result is dropped (`dp_wide`).
        if wrapped || S::undefined() {
            return Err(Stop::Undefined);
        }

        if first_b_index == b_size {
            break;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3176-3180
        gap_dp_reserve_band(
            score_array,
            dp_mem_alloc,
            last_b_index,
            num_extra_cells,
            query_len,
        );

        if last_b_index < b_size.saturating_sub(1) {
            b_size = last_b_index + 1;
        } else {
            while score_gap_row >= best_score - x_dropoff && b_size <= query_len {
                score_array[b_size].best = score_gap_row;
                score_array[b_size].best_gap = score_gap_row - gap_open_extend;
                score_gap_row -= gap_extend;
                b_size += 1;
            }
        }

        if b_size <= query_len {
            score_array[b_size].best = S::MININT;
            score_array[b_size].best_gap = S::MININT;
            b_size += 1;
        }
    }

    Ok((b_offset, a_offset, best_score.score(), dp_cells))
}

// =============================================================================
// TRACEBACK-CAPTURING VERSION OF GAPPED EXTENSION
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-733 (ALIGN_EX function)
// =============================================================================

/// Script operation codes for traceback
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:363-371
const SCRIPT_SUB: u8 = 3; // eGapAlignSub
const SCRIPT_GAP_IN_A: u8 = 0; // eGapAlignDel (gap in query)
const SCRIPT_GAP_IN_B: u8 = 6; // eGapAlignIns (gap in subject)
const SCRIPT_OP_MASK: u8 = 0x07;
const SCRIPT_EXTEND_GAP_A: u8 = 0x10;
const SCRIPT_EXTEND_GAP_B: u8 = 0x40;

#[inline]
fn count_identical_blastna_span(q_span: &[u8], s_span: &[u8]) -> usize {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:800-811
    // The comparison is still byte-for-byte BLASTNA equality; the slice equality
    // fast path only collapses long exact spans before falling back to counting.
    if q_span.as_ptr() == s_span.as_ptr() || (q_span.len() >= 64 && q_span == s_span) {
        return q_span.len();
    }
    q_span
        .iter()
        .zip(s_span.iter())
        .filter(|(q, s)| q == s)
        .count()
}

/// Compute alignment statistics from an edit script.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:745-818 (identity)
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1055-1074 (gap counts)
pub(crate) fn stats_from_edit_ops(
    q_seq: &[u8],
    s_seq: &[u8],
    q_start: usize,
    s_start: usize,
    edit_ops: &[GapEditOp],
) -> (usize, usize, usize, usize) {
    let mut matches = 0usize;
    let mut mismatches = 0usize;
    let mut gap_opens = 0usize;
    let mut gap_letters = 0usize;

    let mut qi = q_start;
    let mut si = s_start;
    for op in edit_ops {
        let num = op.num() as usize;
        match *op {
            GapEditOp::Sub(_) => {
                let available = num
                    .min(q_seq.len().saturating_sub(qi))
                    .min(s_seq.len().saturating_sub(si));
                if available > 0 {
                    let q_span = &q_seq[qi..qi + available];
                    let s_span = &s_seq[si..si + available];
                    let span_matches = count_identical_blastna_span(q_span, s_span);
                    matches += span_matches;
                    mismatches += available - span_matches;
                }
                qi += num;
                si += num;
            }
            GapEditOp::Del(_) => {
                gap_opens += 1;
                gap_letters += num;
                si += num;
            }
            GapEditOp::Ins(_) => {
                gap_opens += 1;
                gap_letters += num;
                qi += num;
            }
        }
    }

    (matches, mismatches, gap_opens, gap_letters)
}

fn extend_gapped_one_direction_with_traceback_with_scratch(
    q_seq: &[u8],
    s_seq: &[u8],
    reward: i32,
    penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    gap_scratch: &mut GapAlignScratch,
) -> (
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<GapEditOp>,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-636,682-727
    // Dispatch point of the SIMD X-drop (traceback, forward half, ALIGN_EX).
    // `..._traceback_scalar` below ports ALIGN_EX. The SIMD kernel runs the same recurrence
    // and the same script bits on vector lanes and records the path with the same walk. Its
    // argument (head of `utils/xdrop_simd.rs`) is that only cells below the X-drop cutoff can
    // differ from the scalar loop, and those are never read. The fence sentinel gives
    // `fence_hit` as in ALIGN_EX. A call that does not fit the lanes runs the scalar path (in
    // `Int4`, or past `dp_fits_int4` or its reach through `dp_wide`).
    // No NCBI counterpart: the SIMD kernel in place of the scalar loop.
    if crate::utils::xdrop_simd::KERNEL_COMPILED && !q_seq.is_empty() && !s_seq.is_empty() {
        use crate::utils::xdrop_simd::{xdrop_align, ColSeq, RowSeq, Scores};
        let rows = RowSeq::Bytes {
            data: q_seq,
            base: -1,
            step: 1,
        };
        let cols = ColSeq {
            data: s_seq,
            base: 0,
            step: 1,
            zero_from: s_seq.len(),
        };
        let scores = match x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix)
            .tables
            .as_deref()
        {
            Some(t) => Scores::Tables { t, n: BLASTNA_SIZE },
            None => Scores::Flat {
                data: &score_matrix[..],
                n: BLASTNA_SIZE,
            },
        };
        let x_r = xdrop_align(
            &rows,
            &cols,
            &scores,
            q_seq.len(),
            s_seq.len(),
            gap_open,
            gap_extend,
            x_drop,
            true,
            true,
            &mut gap_scratch.fast,
        );
        // the chunks of the traceback rows past the scratch's own go back to the pool (`ops` holds
        // the script; `XTrace`)
        gap_scratch.fast.x_trace_release();
        if let Some(r) = x_r {
            crate::utils::xstats::add(&crate::utils::xstats::DP_FAST_CALLS, 1);
            crate::utils::xstats::add(&crate::utils::xstats::NT_TB_CELLS, r.cells);
            let out = if r.fence_hit {
                super::x_fence::x_fence_met();
                (r.a_offset, r.b_offset, r.score, 0, 0, 0, 0, Vec::new())
            } else if r.score <= 0 {
                (0, 0, 0, 0, 0, 0, 0, Vec::new())
            } else {
                // The forward half is recorded end -> start and then reversed.
                let edit_ops = gap_scratch.x_ops_vec(true);
                let (matches, mismatches, gap_opens, gap_letters) =
                    stats_from_edit_ops(q_seq, s_seq, 0, 0, &edit_ops);
                (
                    r.a_offset,
                    r.b_offset,
                    r.score,
                    matches,
                    mismatches,
                    gap_opens,
                    gap_letters,
                    edit_ops,
                )
            };
            return out;
        }
        crate::utils::xstats::add(&crate::utils::xstats::DP_FALLBACK_CALLS, 1);
    }
    extend_gapped_one_direction_with_traceback_scalar(
        q_seq,
        s_seq,
        reward,
        penalty,
        score_matrix,
        gap_open,
        gap_extend,
        x_drop,
        gap_scratch,
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-733
/// The scalar port of ALIGN_EX (forward half), for the calls the SIMD kernel declines: in NCBI's
/// `Int4` for the calls that pass `dp_fits_int4` (rows: `q_seq`, columns: `s_seq`) while their best
/// score stays in its reach, as before, and otherwise through `dp_wide` (from the row where the
/// `Int4` rows stopped, where they did; PD-LOSAT-NCBI-DEFECTS exception #2251, `DpScore`).
/// No NCBI counterpart: never inlined. The vector kernels take nearly every call, and their
/// callers keep the small code they need around the kernel call (inlined, this port's
/// instances made them spill registers on that path).
#[inline(never)]
fn extend_gapped_one_direction_with_traceback_scalar(
    q_seq: &[u8],
    s_seq: &[u8],
    reward: i32,
    penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    gap_scratch: &mut GapAlignScratch,
) -> (
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<GapEditOp>,
) {
    let bounds = x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix).bounds();
    // the letters the call is given (every letter its rows can read; the X-drop or a fence ends them
    // earlier): `q_seq` (rows) and `s_seq` (columns; code 0 past its end)
    let int4 = match dp_fits_int4(
        gap_open,
        gap_extend,
        x_drop,
        bounds,
        q_seq.len(),
        s_seq.len(),
        [q_seq, s_seq],
    ) {
        Some(reach) => match extend_gapped_one_direction_with_traceback_scalar_as::<i32>(
            q_seq,
            s_seq,
            reward,
            penalty,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            Rows { reach, from: None },
            gap_scratch,
        ) {
            Ok(r) => return r,
            Err(stop) => Some(stop),
        },
        None => None,
    };
    dp_wide(
        gap_scratch,
        int4,
        s_seq.len(),
        |sc, rows| {
            extend_gapped_one_direction_with_traceback_scalar_as::<Int4Checked>(
                q_seq,
                s_seq,
                reward,
                penalty,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                rows,
                sc,
            )
        },
        |sc| {
            extend_gapped_one_direction_with_traceback_scalar_as::<i64>(
                q_seq,
                s_seq,
                reward,
                penalty,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                EVERY_ROW,
                sc,
            )
        },
    )
}

fn extend_gapped_one_direction_with_traceback_scalar_as<S: DpScore>(
    q_seq: &[u8],
    s_seq: &[u8],
    _reward: i32,
    _penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    rows: Rows,
    gap_scratch: &mut GapAlignScratch,
) -> Result<
    (
        usize,
        usize,
        i32,
        usize,
        usize,
        usize,
        usize,
        Vec<GapEditOp>,
    ),
    Stop,
> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-733 ALIGN_EX function
    // This is the traceback-capturing version (with `score_only` disabled).

    // No NCBI counterpart: the gap costs and the X-drop in the instance's type (`DpScore`).
    let (gap_open, gap_extend, x_drop) = (S::of(gap_open), S::of(gap_extend), S::of(x_drop));
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:423-426
    let gap_open_extend = gap_open + gap_extend;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:428-429
    let mut x_dropoff = x_drop;
    if x_dropoff < gap_open_extend {
        x_dropoff = gap_open_extend;
    }

    let m = q_seq.len();
    let n = s_seq.len();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:431-432
    if m == 0 || n == 0 {
        return Ok((0, 0, 0, 0, 0, 0, 0, Vec::new()));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:457-460
    let num_extra_cells = if gap_extend > S::ZERO {
        S::extra_cells(gap_open, gap_extend, x_drop)
    } else {
        n + 3
    };

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80 (gap_align->dp_mem)
    let dp_mem_alloc = &mut gap_scratch.dp_mem_alloc;
    let score_array = S::cells(
        &mut gap_scratch.dp_mem,
        &mut gap_scratch.dp_mem_checked,
        &mut gap_scratch.dp_mem_wide,
    );
    let trace_rows = &mut gap_scratch.trace_rows;
    let trace_offsets = &mut gap_scratch.trace_offsets;
    let trace_rows_used = &mut gap_scratch.trace_rows_used;

    let start = match rows.from {
        // No NCBI counterpart: the rows that a run of the `Int4` instance ran before it stopped at
        // its reach, whose cells `dp_wide` gave this instance and whose rows of the edit script
        // are the scratch's (`Stop::Reach`)
        Some(done) => done,
        None => {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:462-468 (ALIGN_EX dp_mem realloc)
            gap_dp_reserve_initial(score_array, dp_mem_alloc, num_extra_cells, n);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:448-450, 472-474 (edit_script/edit_start_offset arrays)
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:438-439 (ALIGN_EX calls s_GapPurgeState)
            gap_reset_traceback_state(trace_rows_used);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:476-489
            // Initialize row 0 (gaps in subject at start)
            let mut score = -gap_open_extend;
            score_array[0].best = S::ZERO;
            score_array[0].best_gap = -gap_open_extend;

            // First edit script row for initial gap extension
            let row0 = gap_alloc_trace_row(trace_rows, trace_offsets, trace_rows_used, 1, 0);
            // NCBI's chunk of `num_extra_cells` is touched only up to `N`; the row's capacity stops
            // there likewise (as BLASTP's `ALIGN_EX`).
            row0.reserve(num_extra_cells.min(n.saturating_add(2)));
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:476-489
            // Keep a placeholder at index 0 so edit_script_row[i] aligns with NCBI's indexing.
            row0[0] = SCRIPT_GAP_IN_A;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:481-490
            let mut b_size = 1usize;
            for i in 1..=n.min(*dp_mem_alloc - 1) {
                if score < -x_dropoff {
                    break;
                }
                score_array[i].best = score;
                score_array[i].best_gap = score - gap_open_extend;
                score -= gap_extend;
                if i < row0.len() {
                    row0[i] = SCRIPT_GAP_IN_A;
                } else {
                    row0.push(SCRIPT_GAP_IN_A);
                }
                b_size = i + 1;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:448-450,492-494
            RowsDone {
                a_index: 0,
                best_score: 0,
                a_offset: 0,
                b_offset: 0,
                first_b_index: 0,
                b_size,
                dp_cells: 0,
                edit_script_num_rows: 100,
            }
        }
    };
    let mut edit_script_num_rows = start.edit_script_num_rows;
    let mut b_size = start.b_size;

    let mut best_score = S::of(start.best_score);
    let mut a_offset = start.a_offset;
    let mut b_offset = start.b_offset;
    let mut first_b_index = start.first_b_index;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-379
    let mut fence_hit = false;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:500-676
    // Main DP loop
    // No NCBI counterpart: NCBI's row loop, its rows in runs over which every value stays in `Int4`
    // (`DpScore::rows_in_reach`; one run of every row but where the best score could come within
    // the largest score of 2^31), and `wrapped`, whether NCBI's X-drop difference left `Int4`
    // (`DpScore::below_best`).
    let mut a_index = start.a_index;
    let mut last_row = a_index;
    let mut wrapped = false;
    loop {
        if a_index == last_row {
            if a_index == m {
                break;
            }
            last_row = match S::rows_in_reach(best_score, rows.reach, a_index + 1, m) {
                Some(last) => last,
                None => {
                    return Err(Stop::Reach(RowsDone {
                        a_index,
                        best_score: best_score.score(),
                        a_offset,
                        b_offset,
                        first_b_index,
                        b_size,
                        dp_cells: 0,
                        edit_script_num_rows,
                    }))
                }
            };
        }
        a_index += 1;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:514-529
        // Allocate new row in edit_script
        if a_index >= edit_script_num_rows {
            edit_script_num_rows *= 2;
            if trace_rows.len() < edit_script_num_rows {
                trace_rows.reserve(edit_script_num_rows - trace_rows.len());
            }
            if trace_offsets.len() < edit_script_num_rows {
                trace_offsets.reserve(edit_script_num_rows - trace_offsets.len());
            }
        }

        // Create new row for this a_index
        let orig_b_index = first_b_index;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:511-519
        // A row holds at most `N + 2 - first_b_index` cells (`b_size <= N + 1`); NCBI's chunk is
        // not touched past them, so the capacity stops there (as BLASTP's `ALIGN_EX`). A large
        // `-xdrop_gap_final` had zero-filled `x_dropoff / gap_extend` bytes per row.
        let row_capacity = if gap_extend > S::ZERO {
            b_size.saturating_sub(first_b_index) + num_extra_cells
        } else {
            n.saturating_add(3).saturating_sub(first_b_index)
        }
        .min(n.saturating_add(2).saturating_sub(first_b_index));
        let edit_script_row = gap_alloc_trace_row(
            trace_rows,
            trace_offsets,
            trace_rows_used,
            row_capacity,
            orig_b_index,
        );

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:541-545
        let qc = q_seq[a_index - 1];

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:559-561
        let mut score_val = S::MININT;
        let mut score_gap_row = S::MININT;
        let mut last_b_index = first_b_index;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-636
        // Inner loop for each subject position
        let score_ptr = score_array.as_mut_ptr();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-665
        // Track the C loop variable after the inner loop. NCBI exposes only
        // this written traceback span for the row; retaining zero-filled tail
        // cells lets traceback read unwritten cells as SCRIPT_GAP_IN_A.
        let mut row_end_b_index = b_size;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:531-539,563-635:
        // Borrow this non-growing row as a slice for the existing main loop.
        // The Vec remains available for NCBI band growth after the borrow ends.
        // Serial Wasm retains Vec row access; native and threaded Wasm use
        // the N12 slice borrow. These artifacts share the same DP loop.
        #[cfg(all(target_arch = "wasm32", not(feature = "wasm-threads")))]
        let trace_row_cells = &mut *edit_script_row;
        #[cfg(not(all(target_arch = "wasm32", not(feature = "wasm-threads"))))]
        let trace_row_cells = edit_script_row.as_mut_slice();
        // No NCBI counterpart: LOSAT_X_STATS work counter (xstats feature); it does not change
        // any value NCBI computes.
        crate::utils::xstats::add(&crate::utils::xstats::NT_TB_ROWS, 1);
        crate::utils::xstats::add(
            &crate::utils::xstats::NT_TB_CELLS,
            (b_size - first_b_index) as u64,
        );
        #[expect(
            clippy::mut_range_bound,
            reason = "NCBI's loop reads its start once and moves first_b_index past a first column that fails X-drop (blast_gapalign.c:563,603-604)"
        )]
        for b_index in first_b_index..b_size {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-578 (b_size can reach N+1; no b_index < N guard).
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:121
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1248-1257
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1591-1593
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1122-1127
            // Column `N` reads the letter past the subject's end: NCBI's sentinel 15, whose
            // scores are half of `INT4_MIN`, where this port reads code 0; that column's
            // `next_score` is never used, so no value of the alignment depends on it.
            let sc = if b_index < n { s_seq[b_index] } else { 0 };
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:569-575
            if sc == FENCE_SENTRY {
                row_end_b_index = b_index;
                fence_hit = true;
                break;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:567-631
            // Safety: b_index is within first_b_index..b_size, and b_size is kept
            // below gap_align->dp_mem_alloc / score_array.len() by the same band
            // growth checks as NCBI ALIGN_EX.
            let cell = unsafe { &mut *score_ptr.add(b_index) };
            let score_gap_col = cell.best_gap;
            let row = (qc as usize) * BLASTNA_SIZE;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-567 (matrix_row lookup)
            // Safety: BLASTNA encoding produces matrix indices 0..16; FENCE_SENTRY
            // was handled above before indexing the BLASTNA matrix.
            let match_score = unsafe { *score_matrix.get_unchecked(row + (sc as usize)) };
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:578
            let next_score = cell.best + S::of(match_score);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:588-599
            // Determine script based on which path gives best score
            let mut script = SCRIPT_SUB;
            let script_col = SCRIPT_EXTEND_GAP_B;
            let script_row = SCRIPT_EXTEND_GAP_A;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:592-598
            // Take a gap in sequence B when the column gap score is strictly higher than the substitution score, then a gap in sequence A when the row gap score is strictly higher than the score so far.
            if score_val < score_gap_col {
                script = SCRIPT_GAP_IN_B;
                score_val = score_gap_col;
            }
            if score_val < score_gap_row {
                script = SCRIPT_GAP_IN_A;
                score_val = score_gap_row;
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:601-632
            // X-drop check
            let below_best = S::below_best(best_score, score_val);
            if below_best > x_dropoff {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:603-606
                if b_index == first_b_index {
                    first_b_index += 1;
                } else {
                    cell.best = S::MININT;
                }
            } else {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:608-631
                last_b_index = b_index;

                // Update best score: NCBI's `score > best_score`, read on the difference (below
                // 0). No NCBI counterpart: below 0 with a score not above the best score is
                // NCBI's difference past `Int4`, wrapped (`DpScore::below_best`), and ends the run.
                if below_best < S::ZERO {
                    if score_val <= best_score {
                        wrapped = true;
                        break;
                    }
                    best_score = score_val;
                    a_offset = a_index;
                    b_offset = b_index;
                }

                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:616-628
                // Update gap scores with extend flags
                score_gap_row -= gap_extend;
                let score_gap_col_ext = score_gap_col - gap_extend;
                // NCBI's `score - gap_open_extend` of the column gap and of the row gap, formed
                // once (one checked operation on `Int4Checked`)
                let open_gap = score_val - gap_open_extend;

                if score_gap_col_ext < open_gap {
                    cell.best_gap = open_gap;
                } else {
                    cell.best_gap = score_gap_col_ext;
                    script += script_col; // Mark as extending existing gap
                }

                if score_gap_row < open_gap {
                    score_gap_row = open_gap;
                } else {
                    script += script_row; // Mark as extending existing gap
                }

                cell.best = score_val;
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:634-635
            score_val = next_score;
            let row_idx = b_index.saturating_sub(orig_b_index);
            if row_idx < trace_row_cells.len() {
                trace_row_cells[row_idx] = script;
            }
        }

        // No NCBI counterpart: a run in which NCBI's X-drop difference left `Int4`, or a run on
        // `Int4Checked` that met a sum past `Int4`, ends here; its result is dropped (`dp_wide`).
        if wrapped || S::undefined() {
            return Err(Stop::Undefined);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:638-639
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:638-639
        if first_b_index == b_size || fence_hit {
            break;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:641-648
        // Reallocate DP memory if needed
        gap_dp_reserve_band(score_array, dp_mem_alloc, last_b_index, num_extra_cells, n);
        let score_ptr = score_array.as_mut_ptr();

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:652-664
        // Band contraction or expansion
        if last_b_index < b_size.saturating_sub(1) {
            b_size = last_b_index + 1;
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:656-663
            // Extend band with gaps
            while score_gap_row >= best_score - x_dropoff && b_size <= n && b_size < *dp_mem_alloc {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:656-663
                // Safety: loop condition keeps b_size below dp_mem_alloc, which is
                // the allocated score_array length maintained by gap_dp_reserve_band.
                let cell = unsafe { &mut *score_ptr.add(b_size) };
                cell.best = score_gap_row;
                cell.best_gap = score_gap_row - gap_open_extend;
                score_gap_row -= gap_extend;
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:661
                let row_idx = b_size.saturating_sub(orig_b_index);
                if row_idx < edit_script_row.len() {
                    edit_script_row[row_idx] = SCRIPT_GAP_IN_A;
                } else {
                    edit_script_row.push(SCRIPT_GAP_IN_A);
                }
                b_size += 1;
            }
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:666-669
        // Keep only the row cells NCBI marks used. This avoids making the
        // allocation slack semantically visible during traceback.
        let used_cells = row_end_b_index
            .max(b_size)
            .saturating_sub(orig_b_index)
            .saturating_add(1);
        if edit_script_row.len() < used_cells {
            edit_script_row.resize(used_cells, SCRIPT_GAP_IN_A);
        } else {
            edit_script_row.truncate(used_cells);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:671-675
        // Sentinel
        if b_size <= n && b_size < *dp_mem_alloc {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:671-675
            // Safety: b_size is checked against dp_mem_alloc / score_array.len().
            let cell = unsafe { &mut *score_ptr.add(b_size) };
            cell.best = S::MININT;
            cell.best_gap = S::MININT;
            b_size += 1;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:678-727
    // Traceback: walk from best position back to origin
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:686-687
    if fence_hit {
        super::x_fence::x_fence_met();
        return Ok((
            a_offset,
            b_offset,
            best_score.score(),
            0,
            0,
            0,
            0,
            Vec::new(),
        ));
    }

    if best_score <= S::ZERO {
        return Ok((0, 0, 0, 0, 0, 0, 0, Vec::new()));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:682-684
    let mut a_index = a_offset;
    let mut b_index = b_offset;
    let mut script = SCRIPT_SUB;

    // Collect operations in reverse order, then reverse at the end.
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-727
    let mut edit_ops: Vec<GapEditOp> = Vec::new();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-726
    // Trace back the edit-script state machine (handling the substitution/gap/default branches).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-726 (traceback uses edit_script rows/offsets)
    while a_index > 0 || b_index > 0 {
        // Get next script from edit_script[a_index]
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-696
        let next_script = gap_trace_script::<S>(
            trace_rows,
            trace_offsets,
            *trace_rows_used,
            a_index,
            b_index,
            rows.reach.walk_checked,
        )
        .ok_or(Stop::Undefined)?;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:698-714
        // Determine actual operation based on current script and extend flags
        match script & SCRIPT_OP_MASK {
            x if x == SCRIPT_GAP_IN_A => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:699-703
                script = next_script & SCRIPT_OP_MASK;
                if next_script & SCRIPT_EXTEND_GAP_A != 0 {
                    script = SCRIPT_GAP_IN_A;
                }
            }
            x if x == SCRIPT_GAP_IN_B => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:705-709
                script = next_script & SCRIPT_OP_MASK;
                if next_script & SCRIPT_EXTEND_GAP_B != 0 {
                    script = SCRIPT_GAP_IN_B;
                }
            }
            _ => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:711-713
                script = next_script & SCRIPT_OP_MASK;
            }
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:716-725
        // Advance indices based on operation
        let op_type = script & SCRIPT_OP_MASK;
        // No NCBI counterpart: a step below row or column 0, where NCBI's indices go negative and
        // its walk reads outside its rows: on `Int4Checked`, and on the `i32` instance where its
        // walk is checked (`Reach::walk_checked`), the walk ends and the run's result is dropped
        // (`dp_wide`); the `i64` instance and the `i32` instance's other walks take no such step
        // (`dp_fits_int4`, (c); `gap_trace_script`) and keep the saturating steps of before.
        let leaves = if op_type == SCRIPT_GAP_IN_A {
            b_index == 0
        } else if op_type == SCRIPT_GAP_IN_B {
            a_index == 0
        } else {
            a_index == 0 || b_index == 0
        };
        if leaves && S::note_undefined(rows.reach.walk_checked) {
            return Err(Stop::Undefined);
        }
        if op_type == SCRIPT_GAP_IN_A {
            // Gap in query (deletion) - only subject advances
            b_index = b_index.saturating_sub(1);
        } else if op_type == SCRIPT_GAP_IN_B {
            // Gap in subject (insertion) - only query advances
            a_index = a_index.saturating_sub(1);
        } else {
            // Substitution - both advance
            a_index = a_index.saturating_sub(1);
            b_index = b_index.saturating_sub(1);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:726
        // Build the run-length encoded edit script directly instead of first
        // allocating an intermediate (op_type, count) vector and converting it.
        gap_edit_ops_add(&mut edit_ops, op_type, 1);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2494-2495
    edit_ops.reverse();

    // Compute statistics from edit script
    let (matches, mismatches, gap_opens, gap_letters) =
        stats_from_edit_ops(q_seq, s_seq, 0, 0, &edit_ops);

    let q_consumed = a_offset;
    let s_consumed = b_offset;

    Ok((
        q_consumed,
        s_consumed,
        best_score.score(),
        matches,
        mismatches,
        gap_opens,
        gap_letters,
        edit_ops,
    ))
}

fn extend_gapped_one_direction_with_traceback_ex_with_scratch(
    q_seq: &[u8],
    s_seq: &[u8],
    len1: usize,
    len2: usize,
    reward: i32,
    penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    reverse: bool,
    gap_scratch: &mut GapAlignScratch,
) -> (
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<GapEditOp>,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-733 (ALIGN_EX)
    if !reverse {
        // Forward extension - use subsequences
        let q_sub = &q_seq[..len1.min(q_seq.len())];
        let s_sub = &s_seq[..len2.min(s_seq.len())];

        return extend_gapped_one_direction_with_traceback_with_scratch(
            q_sub,
            s_sub,
            reward,
            penalty,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            gap_scratch,
        );
    }

    let m = len1;
    let n = len2;
    if m == 0 || n == 0 {
        return (0, 0, 0, 0, 0, 0, 0, Vec::new());
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-636,682-727
    // Dispatch point of the SIMD X-drop (traceback, reverse half, ALIGN_EX
    // with reverse_sequence). The code after this block is the scalar port of ALIGN_EX. The
    // SIMD kernel is the same as for the forward half, with the row and column readers set
    // to walk the sequences backwards, and the script is already in forward order.
    // No NCBI counterpart: the SIMD kernel in place of the scalar loop.
    if crate::utils::xdrop_simd::KERNEL_COMPILED {
        use crate::utils::xdrop_simd::{xdrop_align, ColSeq, RowSeq, Scores};
        let rows = RowSeq::Bytes {
            data: q_seq,
            base: len1 as isize,
            step: -1,
        };
        let cols = ColSeq {
            data: s_seq,
            base: len2 as isize - 1,
            step: -1,
            zero_from: len2,
        };
        let scores = match x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix)
            .tables
            .as_deref()
        {
            Some(t) => Scores::Tables { t, n: BLASTNA_SIZE },
            None => Scores::Flat {
                data: &score_matrix[..],
                n: BLASTNA_SIZE,
            },
        };
        let x_r = xdrop_align(
            &rows,
            &cols,
            &scores,
            len1,
            len2,
            gap_open,
            gap_extend,
            x_drop,
            true,
            true,
            &mut gap_scratch.fast,
        );
        // the chunks of the traceback rows past the scratch's own go back to the pool (`ops` holds
        // the script; `XTrace`)
        gap_scratch.fast.x_trace_release();
        if let Some(r) = x_r {
            let out = if r.fence_hit {
                super::x_fence::x_fence_met();
                (r.a_offset, r.b_offset, r.score, 0, 0, 0, 0, Vec::new())
            } else if r.score <= 0 {
                (0, 0, 0, 0, 0, 0, 0, Vec::new())
            } else {
                // The reverse half is already in forward order as recorded.
                let edit_ops = gap_scratch.x_ops_vec(false);
                let q_sub = &q_seq[..len1.min(q_seq.len())];
                let s_sub = &s_seq[..len2.min(s_seq.len())];
                let (matches, mismatches, gap_opens, gap_letters) =
                    stats_from_edit_ops(q_sub, s_sub, 0, 0, &edit_ops);
                (
                    r.a_offset,
                    r.b_offset,
                    r.score,
                    matches,
                    mismatches,
                    gap_opens,
                    gap_letters,
                    edit_ops,
                )
            };
            return out;
        }
    }

    // No NCBI counterpart: the SIMD kernel declined; the scalar port runs.
    extend_gapped_reverse_with_traceback_scalar(
        q_seq,
        s_seq,
        len1,
        len2,
        score_matrix,
        gap_open,
        gap_extend,
        x_drop,
        gap_scratch,
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-733
/// The scalar port of ALIGN_EX with `reverse_sequence` (the reverse half of a traceback, the first
/// `len1` letters of `q_seq` and `len2` of `s_seq` read from their ends), for the calls the SIMD
/// kernel declines: in NCBI's `Int4` for the calls that pass `dp_fits_int4` (rows: `len1`,
/// columns: `len2`) while their best score stays in its reach, as before, and otherwise through
/// `dp_wide` (from the row where the `Int4` rows stopped, where they did; PD-LOSAT-NCBI-DEFECTS
/// exception #2251, `DpScore`). `len1` and `len2` are at least 1.
/// No NCBI counterpart: never inlined. The vector kernels take nearly every call, and their
/// callers keep the small code they need around the kernel call (inlined, this port's
/// instances made them spill registers on that path).
#[inline(never)]
fn extend_gapped_reverse_with_traceback_scalar(
    q_seq: &[u8],
    s_seq: &[u8],
    len1: usize,
    len2: usize,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    gap_scratch: &mut GapAlignScratch,
) -> (
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<GapEditOp>,
) {
    let bounds = x_prepare_matrix(&mut gap_scratch.x_matrix, score_matrix).bounds();
    // the letters the call is given (every letter its rows can read; the X-drop or a fence ends them
    // earlier): the first `len1` of `q_seq` (rows) and `len2` of `s_seq` (columns; code 0 past them)
    let letters = [
        &q_seq[..len1.min(q_seq.len())],
        &s_seq[..len2.min(s_seq.len())],
    ];
    let int4 = match dp_fits_int4(gap_open, gap_extend, x_drop, bounds, len1, len2, letters) {
        Some(reach) => match extend_gapped_reverse_with_traceback_scalar_as::<i32>(
            q_seq,
            s_seq,
            len1,
            len2,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            Rows { reach, from: None },
            gap_scratch,
        ) {
            Ok(r) => return r,
            Err(stop) => Some(stop),
        },
        None => None,
    };
    dp_wide(
        gap_scratch,
        int4,
        len2,
        |sc, rows| {
            extend_gapped_reverse_with_traceback_scalar_as::<Int4Checked>(
                q_seq,
                s_seq,
                len1,
                len2,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                rows,
                sc,
            )
        },
        |sc| {
            extend_gapped_reverse_with_traceback_scalar_as::<i64>(
                q_seq,
                s_seq,
                len1,
                len2,
                score_matrix,
                gap_open,
                gap_extend,
                x_drop,
                EVERY_ROW,
                sc,
            )
        },
    )
}

fn extend_gapped_reverse_with_traceback_scalar_as<S: DpScore>(
    q_seq: &[u8],
    s_seq: &[u8],
    len1: usize,
    len2: usize,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    rows: Rows,
    gap_scratch: &mut GapAlignScratch,
) -> Result<
    (
        usize,
        usize,
        i32,
        usize,
        usize,
        usize,
        usize,
        Vec<GapEditOp>,
    ),
    Stop,
> {
    let m = len1;
    let n = len2;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:541-545
    // Row letter `i` of the reverse half: the query read from its end.
    #[inline(always)]
    fn get_q(q_seq: &[u8], i: usize, len1: usize) -> u8 {
        q_seq[len1 - i]
    }

    #[inline(always)]
    fn get_s(s_seq: &[u8], j: usize, len2: usize) -> u8 {
        if j >= len2 {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-578 (b_size can reach N+1).
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:121
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1248-1257
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1591-1593
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1122-1127
            // Column `N` reads the letter before the subject's start: NCBI's sentinel 15, whose
            // scores are half of `INT4_MIN`, where this port reads code 0; that column's
            // `next_score` is never used, so no value of the alignment depends on it.
            return 0;
        }
        s_seq[len2 - 1 - j]
    }

    // No NCBI counterpart: the gap costs and the X-drop in the instance's type (`DpScore`).
    let (gap_open, gap_extend, x_drop) = (S::of(gap_open), S::of(gap_extend), S::of(x_drop));
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:423-426
    let gap_open_extend = gap_open + gap_extend;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:428-429
    let mut x_dropoff = x_drop;
    if x_dropoff < gap_open_extend {
        x_dropoff = gap_open_extend;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:457-460
    let num_extra_cells = if gap_extend > S::ZERO {
        S::extra_cells(gap_open, gap_extend, x_drop)
    } else {
        n + 3
    };

    let dp_mem_alloc = &mut gap_scratch.dp_mem_alloc;
    let score_array = S::cells(
        &mut gap_scratch.dp_mem,
        &mut gap_scratch.dp_mem_checked,
        &mut gap_scratch.dp_mem_wide,
    );
    let trace_rows = &mut gap_scratch.trace_rows;
    let trace_offsets = &mut gap_scratch.trace_offsets;
    let trace_rows_used = &mut gap_scratch.trace_rows_used;

    let start = match rows.from {
        // No NCBI counterpart: the rows that a run of the `Int4` instance ran before it stopped at
        // its reach, whose cells `dp_wide` gave this instance and whose rows of the edit script
        // are the scratch's (`Stop::Reach`)
        Some(done) => done,
        None => {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:462-468 (ALIGN_EX dp_mem realloc)
            gap_dp_reserve_initial(score_array, dp_mem_alloc, num_extra_cells, n);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:438-439 (ALIGN_EX calls s_GapPurgeState)
            gap_reset_traceback_state(trace_rows_used);

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:476-489
            let mut score = -gap_open_extend;
            score_array[0].best = S::ZERO;
            score_array[0].best_gap = -gap_open_extend;

            let row0 = gap_alloc_trace_row(trace_rows, trace_offsets, trace_rows_used, 1, 0);
            // NCBI's chunk of `num_extra_cells` is touched only up to `N`; the row's capacity stops
            // there likewise (as BLASTP's `ALIGN_EX`).
            row0.reserve(num_extra_cells.min(n.saturating_add(2)));
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:476-489
            // Keep a placeholder at index 0 so edit_script_row[i] aligns with NCBI's indexing.
            row0[0] = SCRIPT_GAP_IN_A;

            let mut b_size = 1usize;
            for i in 1..=n.min(*dp_mem_alloc - 1) {
                if score < -x_dropoff {
                    break;
                }
                score_array[i].best = score;
                score_array[i].best_gap = score - gap_open_extend;
                score -= gap_extend;
                if i < row0.len() {
                    row0[i] = SCRIPT_GAP_IN_A;
                } else {
                    row0.push(SCRIPT_GAP_IN_A);
                }
                b_size = i + 1;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:448-450,492-494
            RowsDone {
                a_index: 0,
                best_score: 0,
                a_offset: 0,
                b_offset: 0,
                first_b_index: 0,
                b_size,
                dp_cells: 0,
                edit_script_num_rows: 100,
            }
        }
    };
    let mut edit_script_num_rows = start.edit_script_num_rows;
    let mut b_size = start.b_size;

    let mut best_score = S::of(start.best_score);
    let mut a_offset = start.a_offset;
    let mut b_offset = start.b_offset;
    let mut first_b_index = start.first_b_index;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:373-379
    let mut fence_hit = false;

    // No NCBI counterpart: NCBI's row loop, its rows in runs over which every value stays in `Int4`
    // (`DpScore::rows_in_reach`; one run of every row but where the best score could come within
    // the largest score of 2^31), and `wrapped`, whether NCBI's X-drop difference left `Int4`
    // (`DpScore::below_best`).
    let mut a_index = start.a_index;
    let mut last_row = a_index;
    let mut wrapped = false;
    loop {
        if a_index == last_row {
            if a_index == m {
                break;
            }
            last_row = match S::rows_in_reach(best_score, rows.reach, a_index + 1, m) {
                Some(last) => last,
                None => {
                    return Err(Stop::Reach(RowsDone {
                        a_index,
                        best_score: best_score.score(),
                        a_offset,
                        b_offset,
                        first_b_index,
                        b_size,
                        dp_cells: 0,
                        edit_script_num_rows,
                    }))
                }
            };
        }
        a_index += 1;
        if a_index >= edit_script_num_rows {
            edit_script_num_rows *= 2;
            if trace_rows.len() < edit_script_num_rows {
                trace_rows.reserve(edit_script_num_rows - trace_rows.len());
            }
            if trace_offsets.len() < edit_script_num_rows {
                trace_offsets.reserve(edit_script_num_rows - trace_offsets.len());
            }
        }

        let orig_b_index = first_b_index;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:511-519
        // A row holds at most `N + 2 - first_b_index` cells (`b_size <= N + 1`); NCBI's chunk is
        // not touched past them, so the capacity stops there (as BLASTP's `ALIGN_EX`). A large
        // `-xdrop_gap_final` had zero-filled `x_dropoff / gap_extend` bytes per row.
        let row_capacity = if gap_extend > S::ZERO {
            b_size.saturating_sub(first_b_index) + num_extra_cells
        } else {
            n.saturating_add(3).saturating_sub(first_b_index)
        }
        .min(n.saturating_add(2).saturating_sub(first_b_index));
        let edit_script_row = gap_alloc_trace_row(
            trace_rows,
            trace_offsets,
            trace_rows_used,
            row_capacity,
            orig_b_index,
        );

        let qc = get_q(q_seq, a_index, len1);

        let mut score_val = S::MININT;
        let mut score_gap_row = S::MININT;
        let mut last_b_index = first_b_index;

        let score_ptr = score_array.as_mut_ptr();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:563-665
        // Track the C loop variable after the inner loop. NCBI exposes only
        // this written traceback span for the row; retaining zero-filled tail
        // cells lets traceback read unwritten cells as SCRIPT_GAP_IN_A.
        let mut row_end_b_index = b_size;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:531-539,563-635:
        // Borrow this non-growing row as a slice for the existing main loop.
        // The Vec remains available for NCBI band growth after the borrow ends.
        // Serial Wasm retains Vec row access; native and threaded Wasm use
        // the N12 slice borrow. These artifacts share the same DP loop.
        #[cfg(all(target_arch = "wasm32", not(feature = "wasm-threads")))]
        let trace_row_cells = &mut *edit_script_row;
        #[cfg(not(all(target_arch = "wasm32", not(feature = "wasm-threads"))))]
        let trace_row_cells = edit_script_row.as_mut_slice();
        // No NCBI counterpart: LOSAT_X_STATS work counter (xstats feature); it does not change
        // any value NCBI computes.
        crate::utils::xstats::add(&crate::utils::xstats::NT_TB_ROWS, 1);
        crate::utils::xstats::add(
            &crate::utils::xstats::NT_TB_CELLS,
            (b_size - first_b_index) as u64,
        );
        #[expect(
            clippy::mut_range_bound,
            reason = "NCBI's loop reads its start once and moves first_b_index past a first column that fails X-drop (blast_gapalign.c:563,603-604)"
        )]
        for b_index in first_b_index..b_size {
            let sc = get_s(s_seq, b_index, len2);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:569-575
            if sc == FENCE_SENTRY {
                row_end_b_index = b_index;
                fence_hit = true;
                break;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:567-631
            // Safety: b_index is within first_b_index..b_size, and b_size is kept
            // below gap_align->dp_mem_alloc / score_array.len() by the same band
            // growth checks as NCBI ALIGN_EX.
            let cell = unsafe { &mut *score_ptr.add(b_index) };
            let score_gap_col = cell.best_gap;
            let row = (qc as usize) * BLASTNA_SIZE;
            // Safety: BLASTNA encoding produces matrix indices 0..16; FENCE_SENTRY
            // was handled above before indexing the BLASTNA matrix.
            let match_score = unsafe { *score_matrix.get_unchecked(row + (sc as usize)) };
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:578
            let next_score = cell.best + S::of(match_score);

            let mut script = SCRIPT_SUB;
            let script_col = SCRIPT_EXTEND_GAP_B;
            let script_row = SCRIPT_EXTEND_GAP_A;

            if score_val < score_gap_col {
                script = SCRIPT_GAP_IN_B;
                score_val = score_gap_col;
            }
            if score_val < score_gap_row {
                script = SCRIPT_GAP_IN_A;
                score_val = score_gap_row;
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:601-614
            let below_best = S::below_best(best_score, score_val);
            if below_best > x_dropoff {
                if b_index == first_b_index {
                    first_b_index += 1;
                } else {
                    cell.best = S::MININT;
                }
            } else {
                last_b_index = b_index;

                // NCBI's `score > best_score`, read on the difference (below 0). No NCBI
                // counterpart: below 0 with a score not above the best score is NCBI's difference
                // past `Int4`, wrapped (`DpScore::below_best`), and ends the run.
                if below_best < S::ZERO {
                    if score_val <= best_score {
                        wrapped = true;
                        break;
                    }
                    best_score = score_val;
                    a_offset = a_index;
                    b_offset = b_index;
                }

                score_gap_row -= gap_extend;
                let score_gap_col_ext = score_gap_col - gap_extend;
                // NCBI's `score - gap_open_extend` of the column gap and of the row gap, formed
                // once (one checked operation on `Int4Checked`)
                let open_gap = score_val - gap_open_extend;

                if score_gap_col_ext < open_gap {
                    cell.best_gap = open_gap;
                } else {
                    cell.best_gap = score_gap_col_ext;
                    script += script_col;
                }

                if score_gap_row < open_gap {
                    score_gap_row = open_gap;
                } else {
                    script += script_row;
                }

                cell.best = score_val;
            }

            score_val = next_score;
            let row_idx = b_index.saturating_sub(orig_b_index);
            if row_idx < trace_row_cells.len() {
                trace_row_cells[row_idx] = script;
            }
        }

        // No NCBI counterpart: a run in which NCBI's X-drop difference left `Int4`, or a run on
        // `Int4Checked` that met a sum past `Int4`, ends here; its result is dropped (`dp_wide`).
        if wrapped || S::undefined() {
            return Err(Stop::Undefined);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:638-639
        if first_b_index == b_size || fence_hit {
            break;
        }

        gap_dp_reserve_band(score_array, dp_mem_alloc, last_b_index, num_extra_cells, n);
        let score_ptr = score_array.as_mut_ptr();

        if last_b_index < b_size.saturating_sub(1) {
            b_size = last_b_index + 1;
        } else {
            while score_gap_row >= best_score - x_dropoff && b_size <= n && b_size < *dp_mem_alloc {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:656-663
                // Safety: loop condition keeps b_size below dp_mem_alloc, which is
                // the allocated score_array length maintained by gap_dp_reserve_band.
                let cell = unsafe { &mut *score_ptr.add(b_size) };
                cell.best = score_gap_row;
                cell.best_gap = score_gap_row - gap_open_extend;
                score_gap_row -= gap_extend;
                let row_idx = b_size.saturating_sub(orig_b_index);
                if row_idx < edit_script_row.len() {
                    edit_script_row[row_idx] = SCRIPT_GAP_IN_A;
                } else {
                    edit_script_row.push(SCRIPT_GAP_IN_A);
                }
                b_size += 1;
            }
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:666-669
        // Keep only the row cells NCBI marks used. This avoids making the
        // allocation slack semantically visible during traceback.
        let used_cells = row_end_b_index
            .max(b_size)
            .saturating_sub(orig_b_index)
            .saturating_add(1);
        if edit_script_row.len() < used_cells {
            edit_script_row.resize(used_cells, SCRIPT_GAP_IN_A);
        } else {
            edit_script_row.truncate(used_cells);
        }

        if b_size <= n && b_size < *dp_mem_alloc {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:671-675
            // Safety: b_size is checked against dp_mem_alloc / score_array.len().
            let cell = unsafe { &mut *score_ptr.add(b_size) };
            cell.best = S::MININT;
            cell.best_gap = S::MININT;
            b_size += 1;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:686-687
    if fence_hit {
        super::x_fence::x_fence_met();
        return Ok((
            a_offset,
            b_offset,
            best_score.score(),
            0,
            0,
            0,
            0,
            Vec::new(),
        ));
    }

    if best_score <= S::ZERO {
        return Ok((0, 0, 0, 0, 0, 0, 0, Vec::new()));
    }

    let mut a_index = a_offset;
    let mut b_index = b_offset;
    let mut script = SCRIPT_SUB;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-727
    let mut edit_ops: Vec<GapEditOp> = Vec::new();
    while a_index > 0 || b_index > 0 {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-696
        let next_script = gap_trace_script::<S>(
            trace_rows,
            trace_offsets,
            *trace_rows_used,
            a_index,
            b_index,
            rows.reach.walk_checked,
        )
        .ok_or(Stop::Undefined)?;

        match script & SCRIPT_OP_MASK {
            x if x == SCRIPT_GAP_IN_A => {
                script = next_script & SCRIPT_OP_MASK;
                if next_script & SCRIPT_EXTEND_GAP_A != 0 {
                    script = SCRIPT_GAP_IN_A;
                }
            }
            x if x == SCRIPT_GAP_IN_B => {
                script = next_script & SCRIPT_OP_MASK;
                if next_script & SCRIPT_EXTEND_GAP_B != 0 {
                    script = SCRIPT_GAP_IN_B;
                }
            }
            _ => {
                script = next_script & SCRIPT_OP_MASK;
            }
        }

        let op_type = script & SCRIPT_OP_MASK;
        // No NCBI counterpart: a step below row or column 0, where NCBI's indices go negative and
        // its walk reads outside its rows: on `Int4Checked`, and on the `i32` instance where its
        // walk is checked (`Reach::walk_checked`), the walk ends and the run's result is dropped
        // (`dp_wide`); the `i64` instance and the `i32` instance's other walks take no such step
        // (`dp_fits_int4`, (c); `gap_trace_script`) and keep the saturating steps of before.
        let leaves = if op_type == SCRIPT_GAP_IN_A {
            b_index == 0
        } else if op_type == SCRIPT_GAP_IN_B {
            a_index == 0
        } else {
            a_index == 0 || b_index == 0
        };
        if leaves && S::note_undefined(rows.reach.walk_checked) {
            return Err(Stop::Undefined);
        }
        if op_type == SCRIPT_GAP_IN_A {
            b_index = b_index.saturating_sub(1);
        } else if op_type == SCRIPT_GAP_IN_B {
            a_index = a_index.saturating_sub(1);
        } else {
            a_index = a_index.saturating_sub(1);
            b_index = b_index.saturating_sub(1);
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:726
        gap_edit_ops_add(&mut edit_ops, op_type, 1);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2494-2496
    // Reverse traceback already produces the forward preliminary script here.

    let q_sub = &q_seq[..len1.min(q_seq.len())];
    let s_sub = &s_seq[..len2.min(s_seq.len())];
    let (matches, mismatches, gap_opens, gap_letters) =
        stats_from_edit_ops(q_sub, s_sub, 0, 0, &edit_ops);

    let q_consumed = a_offset;
    let s_consumed = b_offset;

    Ok((
        q_consumed,
        s_consumed,
        best_score.score(),
        matches,
        mismatches,
        gap_opens,
        gap_letters,
        edit_ops,
    ))
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80 (BlastGapAlignStruct reuse)
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4609-4647
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4683-4712
/// The gaps at the two ends of a traceback's edit script: NCBI drops them, moves the alignment's
/// ends (`ends` = `final_qs`, `final_qe`, `final_ss`, `final_se`) past them and adds back the cost
/// of each, in `Int4`; LOSAT adds it in 64 bits (PD-LOSAT-NCBI-DEFECTS exception #2251), which is
/// NCBI's sum wherever that fits `Int4`. Returns the score of the trimmed alignment and its ends.
/// No NCBI counterpart: cold and never inlined (a script rarely begins or ends with a gap), so
/// that the traceback's own code holds none of it.
#[cold]
#[inline(never)]
fn trim_end_gaps(
    ops: &mut Vec<GapEditOp>,
    total_score: i64,
    gap_open: i32,
    gap_extend: i32,
    ends: (usize, usize, usize, usize),
) -> (i64, (usize, usize, usize, usize)) {
    let (mut final_qs, mut final_qe, mut final_ss, mut final_se) = ends;
    let gap_cost = |n: u32| i64::from(gap_open) + i64::from(gap_extend) * i64::from(n);
    let mut trimmed_score = total_score;
    let mut start_idx = 0usize;
    while start_idx < ops.len() {
        match ops[start_idx] {
            GapEditOp::Sub(_) => break,
            GapEditOp::Del(n) => {
                trimmed_score += gap_cost(n);
                final_ss = final_ss.saturating_add(n as usize);
            }
            GapEditOp::Ins(n) => {
                trimmed_score += gap_cost(n);
                final_qs = final_qs.saturating_add(n as usize);
            }
        }
        start_idx += 1;
    }

    let mut end_idx = ops.len();
    while end_idx > start_idx {
        match ops[end_idx - 1] {
            GapEditOp::Sub(_) => break,
            GapEditOp::Del(n) => {
                trimmed_score += gap_cost(n);
                final_se = final_se.saturating_sub(n as usize);
            }
            GapEditOp::Ins(n) => {
                trimmed_score += gap_cost(n);
                final_qe = final_qe.saturating_sub(n as usize);
            }
        }
        end_idx -= 1;
    }

    // Match NCBI's in-place edit-script shortening; avoid cloning the retained middle slice into
    // a new Vec.
    if end_idx < ops.len() {
        ops.truncate(end_idx);
    }
    if start_idx > 0 {
        ops.drain(0..start_idx);
    }
    (trimmed_score, (final_qs, final_qe, final_ss, final_se))
}

#[inline]
fn debug_coords_traceback_enabled(qs: usize, ss: usize) -> bool {
    // No NCBI counterpart: debug print (LOSAT_DEBUG_COORDS, read once);
    // it does not change any value NCBI computes.
    let debug_all = crate::utils::xenv::debug_coords_is_some();
    let Some(filter) = crate::utils::xenv::debug_coords_start() else {
        return debug_all;
    };
    let filter = filter.to_string_lossy();
    let Some((q_filter, s_filter)) = filter.split_once(',') else {
        return false;
    };

    q_filter.trim().parse::<usize>().ok() == Some(qs)
        && s_filter.trim().parse::<usize>().ok() == Some(ss)
}

pub(crate) fn extend_gapped_heuristic_with_traceback_with_scratch(
    q_seq: &[u8],
    s_seq: &[u8],
    qs: usize,
    ss: usize,
    len: usize,
    reward: i32,
    penalty: i32,
    score_matrix: &BlastnaMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    gap_scratch: &mut GapAlignScratch,
) -> (
    usize,
    usize,
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<GapEditOp>,
) {
    // Bounds validation
    if qs >= q_seq.len() || ss >= s_seq.len() {
        return (qs, qs, ss, ss, 0, 0, 0, 0, 0, Vec::new());
    }

    let len = len.min(q_seq.len() - qs).min(s_seq.len() - ss);
    if len == 0 {
        return (qs, qs, ss, ss, 0, 0, 0, 0, 0, Vec::new());
    }

    // NCBI blastn uses a single gapped start point; left extension includes it.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4601-4647
    let seed_len = 1usize;

    // Left extension (reverse direction, start included)
    let left_q_len = qs + seed_len;
    let left_s_len = ss + seed_len;

    let (
        left_q_consumed,
        left_s_consumed,
        left_score,
        _left_matches,
        _left_mismatches,
        _left_gaps,
        _left_gap_letters,
        left_edit_ops,
    ) = if left_q_len > 0 && left_s_len > 0 {
        extend_gapped_one_direction_with_traceback_ex_with_scratch(
            q_seq,
            s_seq,
            left_q_len,
            left_s_len,
            reward,
            penalty,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            true, // reverse for left extension
            gap_scratch,
        )
    } else {
        (0, 0, 0, 0, 0, 0, 0, Vec::new())
    };

    // Right extension (forward direction, start excluded)
    let right_q_start = qs + seed_len;
    let right_s_start = ss + seed_len;
    let right_q_len = q_seq.len().saturating_sub(right_q_start);
    let right_s_len = s_seq.len().saturating_sub(right_s_start);

    let (
        right_q_consumed,
        right_s_consumed,
        right_score,
        _right_matches,
        _right_mismatches,
        _right_gaps,
        _right_gap_letters,
        right_edit_ops,
    ) = if right_q_len > 0 && right_s_len > 0 {
        extend_gapped_one_direction_with_traceback_with_scratch(
            &q_seq[right_q_start..],
            &s_seq[right_s_start..],
            reward,
            penalty,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop,
            gap_scratch,
        )
    } else {
        (0, 0, 0, 0, 0, 0, 0, Vec::new())
    };

    // Combine coordinates (NCBI: start included on left, excluded on right)
    let mut final_qs = qs + seed_len - left_q_consumed;
    let mut final_qe = qs + seed_len + right_q_consumed;
    let mut final_ss = ss + seed_len - left_s_consumed;
    let mut final_se = ss + seed_len + right_s_consumed;

    let mut total_score = i64::from(left_score) + i64::from(right_score);
    let debug_traceback = debug_coords_traceback_enabled(qs, ss);
    let left_edit_ops_trace = if debug_traceback {
        Some(format_gap_edit_ops_for_trace(&left_edit_ops))
    } else {
        None
    };
    let right_edit_ops_trace = if debug_traceback {
        Some(format_gap_edit_ops_for_trace(&right_edit_ops))
    } else {
        None
    };

    // Combine edit scripts: left_ops + right_ops (merge if needed).
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2498-2534
    // Use the left traceback Vec as the final GapEditScript buffer and move the
    // right traceback ops into it, avoiding the old left copy plus right slice copy.
    let left_edit_op_count = left_edit_ops.len();
    let right_edit_op_count = right_edit_ops.len();
    // The HSP's list is made once with room for both halves; the halves' vectors go back to the
    // scratch (`x_spare_ops`).
    let mut combined_edit_ops = Vec::with_capacity(left_edit_op_count + right_edit_op_count);
    combined_edit_ops.extend_from_slice(&left_edit_ops);
    if !right_edit_ops.is_empty() {
        let mut right_iter = right_edit_ops.iter().copied();
        if let Some(first_right) = right_iter.next() {
            if let Some(last) = combined_edit_ops.last_mut() {
                if same_gap_edit_op_type(*last, first_right) {
                    add_gap_edit_op_count(last, first_right.num());
                } else {
                    combined_edit_ops.push(first_right);
                }
            } else {
                combined_edit_ops.push(first_right);
            }
        }
        combined_edit_ops.extend(right_iter);
    }
    for spare in [left_edit_ops, right_edit_ops] {
        if spare.capacity() > 0 && gap_scratch.x_spare_ops.len() < 2 {
            gap_scratch.x_spare_ops.push(spare);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4683-4712
    // A script that begins or ends with a gap loses those gaps (`trim_end_gaps`).
    let gap_op = |op: Option<&GapEditOp>| op.is_some_and(|op| !matches!(op, GapEditOp::Sub(_)));
    if gap_op(combined_edit_ops.first()) || gap_op(combined_edit_ops.last()) {
        let (score, ends) = trim_end_gaps(
            &mut combined_edit_ops,
            total_score,
            gap_open,
            gap_extend,
            (final_qs, final_qe, final_ss, final_se),
        );
        total_score = score;
        (final_qs, final_qe, final_ss, final_se) = ends;
    }
    let total_score = alignment_score(total_score);

    let (total_matches, total_mismatches, total_gaps, total_gap_letters) =
        stats_from_edit_ops(q_seq, s_seq, final_qs, final_ss, &combined_edit_ops);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4609-4647
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4683-4712
    if debug_traceback {
        crate::report::ostream::diag_line!(
            "[COORDS_TRACEBACK] start=({}, {}) left=q{} s{} score={} ops={} left_ops={} right=q{} s{} score={} ops={} right_ops={} final=q{}..{} s{}..{} total_score={} trimmed_ops={} final_ops={}",
            qs,
            ss,
            left_q_consumed,
            left_s_consumed,
            left_score,
            left_edit_op_count,
            left_edit_ops_trace.as_deref().unwrap_or("[]"),
            right_q_consumed,
            right_s_consumed,
            right_score,
            right_edit_op_count,
            right_edit_ops_trace.as_deref().unwrap_or("[]"),
            final_qs,
            final_qe,
            final_ss,
            final_se,
            total_score,
            combined_edit_ops.len(),
            format_gap_edit_ops_for_trace(&combined_edit_ops)
        );
    }

    (
        final_qs,
        final_qe,
        final_ss,
        final_se,
        total_score,
        total_matches,
        total_mismatches,
        total_gaps,
        total_gap_letters,
        combined_edit_ops,
    )
}

#[cfg(test)]
#[path = "gapped_tests.rs"]
mod tests;
