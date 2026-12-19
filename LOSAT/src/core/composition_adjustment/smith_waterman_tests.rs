//! Tests of the Smith-Waterman kernels on hand-made rows (the brute-force reference below fills
//! NCBI's three-score recurrence on whole matrices instead of one rolling row).

use super::super::compo_scale::COMPO_SCORE_MIN;
use super::*;

/// A PSSM row source: `rows[query_pos]`.
fn pssm<'a>(rows: &'a [[i32; BLASTAA_SIZE]]) -> impl Fn(usize) -> &'a [i32; BLASTAA_SIZE] + 'a {
    move |pos| &rows[pos]
}

/// A row that scores `hit` for the letters of `letters` and `miss` for every other.
fn row(letters: &[u8], hit: i32, miss: i32) -> [i32; BLASTAA_SIZE] {
    let mut row = [miss; BLASTAA_SIZE];
    for &letter in letters {
        row[letter as usize] = hit;
    }
    row
}

/// The rows of an identity scoring of `query` (a square matrix read by the query's letters, NCBI's
/// `matrix[query[queryPos]]`).
fn identity_matrix(hit: i32, miss: i32) -> Vec<[i32; BLASTAA_SIZE]> {
    (0..BLASTAA_SIZE)
        .map(|letter| row(&[letter as u8], hit, miss))
        .collect()
}

/// NCBI's recurrence on whole matrices: `h` the cell's score, `e` the gap in the subject (along
/// the row), `f` the gap in the query (down the column), the forbidden cells' diagonal at
/// `COMPO_SCORE_MIN`; the best cell is the first strict maximum in the scan order.
fn reference_score_only(
    subject: &[u8],
    query_rows: &[[i32; BLASTAA_SIZE]],
    gap_open: i32,
    gap_extend: i32,
    forbidden: &dyn Fn(usize, usize) -> bool,
) -> (i32, usize, usize) {
    let m = query_rows.len();
    let n = subject.len();
    let cost = gap_open + gap_extend;
    let mut h = vec![vec![0i32; n + 1]; m + 1];
    let mut f_prev = vec![-gap_open; n + 1];
    let mut best = (0, 0, 0);
    for i in 1..=m {
        let mut e = -gap_open;
        let mut f_row = vec![-gap_open; n + 1];
        for j in 1..=n {
            e = (h[i][j - 1] - cost).max(e - gap_extend);
            let f = (h[i - 1][j] - cost).max(f_prev[j] - gap_extend);
            let diagonal = if forbidden(i - 1, j - 1) {
                COMPO_SCORE_MIN
            } else {
                h[i - 1][j - 1] + query_rows[i - 1][subject[j - 1] as usize]
            };
            h[i][j] = diagonal.max(0).max(e).max(f);
            f_row[j] = f;
            if h[i][j] > best.0 {
                best = (h[i][j], j - 1, i - 1);
            }
        }
        f_prev = f_row;
    }
    best
}

fn score_only(
    subject: &[u8],
    query_rows: &[[i32; BLASTAA_SIZE]],
    forbidden: &ForbiddenRanges,
) -> SwEnd {
    smith_waterman_score_only(
        subject,
        query_rows.len(),
        pssm(query_rows),
        11,
        1,
        forbidden,
        &mut SwScratch::new(),
    )
}

fn find_start(
    subject: &[u8],
    query_rows: &[[i32; BLASTAA_SIZE]],
    end: SwEnd,
    forbidden: &ForbiddenRanges,
) -> SwStart {
    smith_waterman_find_start(
        subject,
        pssm(query_rows),
        11,
        1,
        end.match_end,
        end.query_end,
        end.score,
        forbidden,
        &mut SwScratch::new(),
    )
}

// A position-specific row source: the profile A C D (one row each) on the subject W A C D W:
// score 3 x 5 ending at (2, 3), starting at (0, 1).
#[test]
fn a_profile_aligns_where_its_rows_score() {
    let rows = [row(&[1], 5, -3), row(&[3], 5, -3), row(&[4], 5, -3)];
    let subject = [17, 1, 3, 4, 17];
    let none = ForbiddenRanges::new();
    let end = score_only(&subject, &rows, &none);
    assert_eq!(
        end,
        SwEnd {
            score: 15,
            match_end: 3,
            query_end: 2
        }
    );
    assert_eq!(
        find_start(&subject, &rows, end, &none),
        SwStart {
            score: 15,
            match_start: 1,
            query_start: 0
        }
    );
}

// The square matrix through the query's letters (NCBI's `matrix[query[queryPos]]`) is a row
// source of the same kernel.
#[test]
fn a_square_matrix_is_a_row_source_too() {
    let matrix = identity_matrix(4, -2);
    let query = [1u8, 3, 4, 5];
    let subject = [1u8, 3, 4, 5];
    let end = smith_waterman_score_only(
        &subject,
        query.len(),
        |pos| &matrix[query[pos] as usize],
        11,
        1,
        &ForbiddenRanges::new(),
        &mut SwScratch::new(),
    );
    assert_eq!((end.score, end.match_end, end.query_end), (16, 3, 3));
}

// Two cells of the best score: the score-only scan keeps the first (the lower query position,
// then the lower subject position); the find-start scan from the second best end runs backwards.
#[test]
fn ties_keep_the_first_cell_of_each_scan() {
    let rows = [row(&[1], 6, -9), row(&[1], 6, -9)];
    // Query rows 0 and 1 both score A; the subject A x A: the best 6 first at (0, 0).
    let subject = [1, 20, 1];
    let none = ForbiddenRanges::new();
    let end = score_only(&subject, &rows, &none);
    assert_eq!((end.score, end.query_end, end.match_end), (6, 0, 0));
    // From the end (1, 2) with 6: the reverse scan reaches 6 at once.
    let start = find_start(
        &subject,
        &rows,
        SwEnd {
            score: 6,
            match_end: 2,
            query_end: 1,
        },
        &none,
    );
    assert_eq!(
        (start.score, start.query_start, start.match_start),
        (6, 1, 2)
    );
}

// A forbidden range over the best cell moves the alignment to the next best; a range pushed for
// query positions [start, end) holds subject positions [match_start, match_end] (the end
// included).
#[test]
fn forbidden_ranges_cover_the_best_cell() {
    let rows = [row(&[1], 5, -3), row(&[3], 5, -3), row(&[4], 5, -3)];
    // A C D twice; the first copy scores 15 and ends first.
    let subject = [1, 3, 4, 17, 17, 1, 3, 4];
    let mut forbidden = ForbiddenRanges::new();
    forbidden.initialize(rows.len());
    let first = score_only(&subject, &rows, &forbidden);
    assert_eq!((first.score, first.query_end, first.match_end), (15, 2, 2));
    forbidden.push(0, 3, 0, 2);
    let second = score_only(&subject, &rows, &forbidden);
    assert_eq!(
        (second.score, second.query_end, second.match_end),
        (15, 2, 7)
    );
    let start = find_start(&subject, &rows, second, &forbidden);
    assert_eq!((start.query_start, start.match_start), (0, 5));
    // The range's end is included: [0, 4] leaves the second copy only from subject position 5.
    forbidden.clear();
    forbidden.push(0, 3, 0, 4);
    assert_eq!(score_only(&subject, &rows, &forbidden).match_end, 7);
    // The query end is not included: position 2 keeps no range, so D at subject position 2 still
    // scores 5 alone (and the second copy wins).
    forbidden.clear();
    forbidden.push(0, 2, 0, 7);
    let left = score_only(&subject, &rows, &forbidden);
    assert_eq!((left.score, left.query_end, left.match_end), (5, 2, 2));
    // Cleared ranges forbid nothing.
    forbidden.clear();
    assert_eq!(score_only(&subject, &rows, &forbidden), first);
}

// Ranges at the ends of the subject: position 0 and the last position.
#[test]
fn ranges_at_the_ends() {
    let rows = [row(&[1], 7, -4)];
    let subject = [1, 2, 2, 1];
    let mut forbidden = ForbiddenRanges::new();
    forbidden.initialize(1);
    forbidden.push(0, 1, 0, 0);
    let end = score_only(&subject, &rows, &forbidden);
    assert_eq!((end.score, end.match_end), (7, 3));
    forbidden.push(0, 1, 3, 3);
    let end = score_only(&subject, &rows, &forbidden);
    assert_eq!((end.score, end.query_end, end.match_end), (0, 0, 0));
}

// Empty windows: no rows or no subject letters give score 0 at (0, 0).
#[test]
fn empty_windows_score_zero() {
    let none = ForbiddenRanges::new();
    let rows = [row(&[1], 5, -3)];
    assert_eq!(
        score_only(&[], &rows, &none),
        SwEnd {
            score: 0,
            match_end: 0,
            query_end: 0
        }
    );
    assert_eq!(
        score_only(&[1, 2], &[], &none),
        SwEnd {
            score: 0,
            match_end: 0,
            query_end: 0
        }
    );
    // A score of 0 to reach (the score-only scan found no positive cell): the scan stops after its
    // first cell, whose score 0 leaves the start at (0, 0).
    let start = find_start(
        &[1, 2],
        &rows,
        SwEnd {
            score: 0,
            match_end: 1,
            query_end: 0,
        },
        &none,
    );
    assert_eq!(
        start,
        SwStart {
            score: 0,
            match_start: 0,
            query_start: 0
        }
    );
}

// The reverse scan stops where the best score first reaches the score to find, even inside a row,
// and gaps count as NCBI's (open 11 + extend 1 per letter).
#[test]
fn the_find_start_scan_stops_at_the_score() {
    // Query rows: A A A ... (each 9 for A), subject A A A A: the best 36 on the diagonal.
    let rows = [row(&[1], 9, -9); 4];
    let subject = [1, 1, 1, 1];
    let none = ForbiddenRanges::new();
    let end = score_only(&subject, &rows, &none);
    assert_eq!((end.score, end.query_end, end.match_end), (36, 3, 3));
    let start = find_start(&subject, &rows, end, &none);
    assert_eq!(
        (start.score, start.query_start, start.match_start),
        (36, 0, 0)
    );
    // With 18 to reach, the scan stops at the second cell of the diagonal.
    let start = find_start(&subject, &rows, SwEnd { score: 18, ..end }, &none);
    assert_eq!(
        (start.score, start.query_start, start.match_start),
        (18, 2, 2)
    );
}

/// A small xorshift for the random rows of the reference test.
struct XorShift(u64);

impl XorShift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

// The rolling row of the kernel gives the whole-matrix recurrence's score and end, with and
// without forbidden ranges, on random rows with gaps cheap enough to be taken; one scratch serves
// every case (the rows' marks of their ranges are cleared after each row).
#[test]
fn the_score_only_scan_equals_the_whole_matrix_recurrence() {
    let mut random = XorShift(0x5eed_1234_abcd_0001);
    let mut scratch = SwScratch::new();
    for case in 0..400 {
        let m = random.below(12) as usize;
        let n = random.below(14) as usize;
        let rows: Vec<[i32; BLASTAA_SIZE]> = (0..m)
            .map(|_| {
                let mut row = [0; BLASTAA_SIZE];
                for score in row.iter_mut() {
                    *score = random.below(15) as i32 - 9;
                }
                row
            })
            .collect();
        let subject: Vec<u8> = (0..n).map(|_| random.below(6) as u8 + 1).collect();
        let (gap_open, gap_extend) = (random.below(4) as i32, random.below(3) as i32 + 1);
        let mut forbidden = ForbiddenRanges::new();
        forbidden.initialize(m);
        for _ in 0..random.below(3) {
            if m == 0 || n == 0 {
                break;
            }
            let q0 = random.below(m as u64) as i32;
            let q1 = q0 + random.below((m as i32 - q0) as u64 + 1) as i32;
            let s0 = random.below(n as u64) as i32;
            let s1 = s0 + random.below(3) as i32;
            forbidden.push(q0, q1, s0, s1);
        }
        let is_forbidden = |q: usize, s: usize| {
            forbidden
                .at(q)
                .iter()
                .any(|&(a, b)| s as i32 >= a && s as i32 <= b)
        };
        let expected = reference_score_only(&subject, &rows, gap_open, gap_extend, &is_forbidden);
        let end = smith_waterman_score_only(
            &subject,
            m,
            pssm(&rows),
            gap_open,
            gap_extend,
            &forbidden,
            &mut scratch,
        );
        assert_eq!(
            (end.score, end.match_end, end.query_end),
            expected,
            "case {case}"
        );
        // The find-start scan returns the score it was asked for, at a cell no later than the end.
        if end.score > 0 {
            let start = smith_waterman_find_start(
                &subject,
                pssm(&rows),
                gap_open,
                gap_extend,
                end.match_end,
                end.query_end,
                end.score,
                &forbidden,
                &mut scratch,
            );
            assert_eq!(start.score, end.score, "case {case}");
            assert!(start.query_start <= end.query_end && start.match_start <= end.match_end);
            assert!(
                !is_forbidden(start.query_start, start.match_start),
                "case {case}"
            );
        }
    }
}

/// The scans as they were before the gap along the row was carried alone (dev e6e9a61ad): each
/// cell takes the gap along the row from the score of the cell before it, in NCBI's order of the
/// cell's terms. The reference of the kernel's cell (`cell`) in the tests below; its maxima are
/// `i32::max`, not the kernel's `cmov_max`, so that the reference shares no operation of the cell.
mod before_k1 {
    use super::*;

    fn padded_row(row: &[i32; BLASTAA_SIZE]) -> [i32; ROW_SLOTS_BEFORE] {
        let mut padded = [0; ROW_SLOTS_BEFORE];
        padded[..BLASTAA_SIZE].copy_from_slice(row);
        padded
    }

    const ROW_SLOTS_BEFORE: usize = 32;

    /// The scans' memory as it was: the subject's letters, the columns and the marks of the
    /// forbidden ranges.
    fn scan(subject: &[u8], gap_open: i32) -> (Vec<u8>, Vec<SwGapInfo>, Vec<bool>) {
        let letters = subject.iter().map(|&l| row_column(l) as u8).collect();
        let column = SwGapInfo {
            no_gap: 0,
            gap_exists: -gap_open,
        };
        (
            letters,
            vec![column; subject.len()],
            vec![false; subject.len()],
        )
    }

    fn blocked_row(blocked: &mut [bool], ranges: &[(i32, i32)], value: bool) {
        let last = blocked.len() as i64 - 1;
        for &(start, end) in ranges {
            let (start, end) = (i64::from(start).max(0), i64::from(end).min(last));
            if start <= end {
                blocked[start as usize..=end as usize].fill(value);
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn cell(
        new_score: &mut i32,
        prev_score_gap_match_seq: &mut i32,
        prev_score_no_gap_match_seq: &mut i32,
        column: &mut SwGapInfo,
        substitution: Option<i32>,
        new_gap_cost: i32,
        gap_extend: i32,
    ) {
        *prev_score_gap_match_seq =
            (*prev_score_gap_match_seq - gap_extend).max(*new_score - new_gap_cost);
        let continue_gap_score = (column.gap_exists - gap_extend).max(column.no_gap - new_gap_cost);
        let diagonal = match substitution {
            None => COMPO_SCORE_MIN,
            Some(substitution) => *prev_score_no_gap_match_seq + substitution,
        };
        let score = diagonal
            .max(0)
            .max(continue_gap_score)
            .max(*prev_score_gap_match_seq);
        *prev_score_no_gap_match_seq = column.no_gap;
        column.no_gap = score;
        column.gap_exists = continue_gap_score;
        *new_score = score;
    }

    fn substitution(row: &[i32; ROW_SLOTS_BEFORE], blocked: bool, letter: u8) -> Option<i32> {
        if blocked {
            None
        } else {
            Some(row[usize::from(letter) & (ROW_SLOTS_BEFORE - 1)])
        }
    }

    fn score_only_row(
        subject: &[u8],
        row: &[i32; ROW_SLOTS_BEFORE],
        blocked: &[bool],
        score_vector: &mut [SwGapInfo],
        (gap_open, gap_extend): (i32, i32),
        mut best: i32,
    ) -> Option<(i32, usize)> {
        let new_gap_cost = gap_open + gap_extend;
        let mut found = None;
        let mut new_score = 0;
        let mut prev_score_no_gap_match_seq = 0;
        let mut prev_score_gap_match_seq = -gap_open;
        for (match_seq_pos, ((&letter, column), &blocked)) in subject
            .iter()
            .zip(score_vector.iter_mut())
            .zip(blocked)
            .enumerate()
        {
            cell(
                &mut new_score,
                &mut prev_score_gap_match_seq,
                &mut prev_score_no_gap_match_seq,
                column,
                substitution(row, blocked, letter),
                new_gap_cost,
                gap_extend,
            );
            if new_score > best {
                best = new_score;
                found = Some((best, match_seq_pos));
            }
        }
        found
    }

    #[allow(clippy::too_many_arguments)]
    fn find_start_row(
        subject: &[u8],
        row: &[i32; ROW_SLOTS_BEFORE],
        blocked: &[bool],
        score_vector: &mut [SwGapInfo],
        match_end: usize,
        (gap_open, gap_extend): (i32, i32),
        mut best: i32,
        score_in: i32,
    ) -> (Option<(i32, usize)>, bool) {
        let new_gap_cost = gap_open + gap_extend;
        let mut found = None;
        let mut new_score = 0;
        let mut prev_score_no_gap_match_seq = 0;
        let mut prev_score_gap_match_seq = -gap_open;
        for (match_seq_pos, ((&letter, column), &blocked)) in subject[..=match_end]
            .iter()
            .zip(score_vector[..=match_end].iter_mut())
            .zip(&blocked[..=match_end])
            .enumerate()
            .rev()
        {
            cell(
                &mut new_score,
                &mut prev_score_gap_match_seq,
                &mut prev_score_no_gap_match_seq,
                column,
                substitution(row, blocked, letter),
                new_gap_cost,
                gap_extend,
            );
            if new_score > best {
                best = new_score;
                found = Some((best, match_seq_pos));
            }
            if best >= score_in {
                return (found, true);
            }
        }
        (found, false)
    }

    pub(super) fn score_only<'r, F>(
        subject: &[u8],
        query_length: usize,
        rows: F,
        gap_open: i32,
        gap_extend: i32,
        forbidden: &ForbiddenRanges,
    ) -> SwEnd
    where
        F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
    {
        let (subject, mut score_vector, mut blocked) = scan(subject, gap_open);
        let (mut best_score, mut best_query_pos, mut best_match_seq_pos) = (0, 0, 0);
        for query_pos in 0..query_length {
            let row = &padded_row(rows(query_pos));
            let ranges = forbidden.at(query_pos);
            blocked_row(&mut blocked, ranges, true);
            let found = score_only_row(
                &subject,
                row,
                &blocked,
                &mut score_vector,
                (gap_open, gap_extend),
                best_score,
            );
            blocked_row(&mut blocked, ranges, false);
            if let Some((score, match_seq_pos)) = found {
                best_score = score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
        }
        SwEnd {
            score: best_score.max(0),
            match_end: best_match_seq_pos,
            query_end: best_query_pos,
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn find_start<'r, F>(
        subject: &[u8],
        rows: F,
        gap_open: i32,
        gap_extend: i32,
        match_end: usize,
        query_end: usize,
        score_in: i32,
        forbidden: &ForbiddenRanges,
    ) -> SwStart
    where
        F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
    {
        if subject.is_empty() {
            return SwStart {
                score: 0,
                match_start: 0,
                query_start: 0,
            };
        }
        let (subject, mut score_vector, mut blocked) = scan(subject, gap_open);
        let (mut best_score, mut best_query_pos, mut best_match_seq_pos) = (0, 0, 0);
        for query_pos in (0..=query_end).rev() {
            let row = &padded_row(rows(query_pos));
            let ranges = forbidden.at(query_pos);
            blocked_row(&mut blocked, ranges, true);
            let (found, reached) = find_start_row(
                &subject,
                row,
                &blocked,
                &mut score_vector,
                match_end,
                (gap_open, gap_extend),
                best_score,
                score_in,
            );
            blocked_row(&mut blocked, ranges, false);
            if let Some((score, match_seq_pos)) = found {
                best_score = score;
                best_query_pos = query_pos;
                best_match_seq_pos = match_seq_pos;
            }
            if reached {
                break;
            }
        }
        SwStart {
            score: best_score.max(0),
            match_start: best_match_seq_pos,
            query_start: best_query_pos,
        }
    }
}

/// Gap costs `(open, extend)` of the comparison with `before_k1`: 0 and negative openings (the
/// identity of `cell` holds for every integer opening), NCBI's defaults, the redo's costs scaled by
/// 32 (BLOSUM62's 11/1), and the largest pair that the matrix tables accept (32767/32767, the
/// ungapped row) scaled by 32 and by 100.
const GAP_COSTS: [(i32, i32); 10] = [
    (0, 1),
    (0, 7),
    (-1, 1),
    (-3, 4),
    (11, 1),
    (9, 2),
    (352, 32),
    (32767 * 32, 32767 * 32),
    (32767 * 100, 32767 * 100),
    (1, 3),
];

/// `count` rows of a square matrix read through random query letters (NCBI's
/// `matrix[query[queryPos]]`) or of a random PSSM (`matrix[queryPos]`), each score `scale` times a
/// value in `low..=high`.
fn random_rows(
    random: &mut XorShift,
    count: usize,
    square: bool,
    (low, high, scale): (i32, i32, i32),
) -> Vec<[i32; BLASTAA_SIZE]> {
    let score =
        |random: &mut XorShift| (low + random.below((high - low + 1) as u64) as i32) * scale;
    if square {
        let matrix: Vec<[i32; BLASTAA_SIZE]> = (0..BLASTAA_SIZE)
            .map(|_| std::array::from_fn(|_| score(random)))
            .collect();
        (0..count)
            .map(|_| matrix[random.below(BLASTAA_SIZE as u64) as usize])
            .collect()
    } else {
        (0..count)
            .map(|_| std::array::from_fn(|_| score(random)))
            .collect()
    }
}

/// Random forbidden ranges as the round loop pushes them (query positions `[q0, q1)`, subject
/// positions `[s0, s1]`), some past the subject's ends.
fn random_ranges(random: &mut XorShift, m: usize, n: usize) -> ForbiddenRanges {
    let mut forbidden = ForbiddenRanges::new();
    forbidden.initialize(m);
    if m > 0 && n > 0 {
        for _ in 0..random.below(4) {
            let q0 = random.below(m as u64) as i32;
            let q1 = q0 + random.below((m as i32 - q0) as u64 + 1) as i32;
            let s0 = random.below(n as u64 + 2) as i32 - 1;
            let s1 = s0 + random.below(n as u64 / 2 + 2) as i32;
            forbidden.push(q0, q1, s0, s1);
        }
    }
    forbidden
}

/// Compares both scans with `before_k1` on one window: the score-only scan's
/// `(score, query_end, match_end)`, then the find-start scan from that end for its score, for half
/// of it and for one more (a score not reached: the scan runs to its last row). Each scan runs as
/// the search runs it (on a CPU with AVX2, compiled for it with its cells in `Lane0`) and with its
/// cells in `i32`, the scans of every other CPU.
fn assert_same_as_before_k1(
    subject: &[u8],
    rows: &[[i32; BLASTAA_SIZE]],
    (gap_open, gap_extend): (i32, i32),
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
    case: &str,
) {
    let m = rows.len();
    let before = before_k1::score_only(subject, m, pssm(rows), gap_open, gap_extend, forbidden);
    let end = smith_waterman_score_only(
        subject,
        m,
        pssm(rows),
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    );
    assert_eq!(end, before, "score-only scan, {case}");
    let plain = score_only_scan::<i32, _>(
        subject,
        m,
        pssm(rows),
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    );
    assert_eq!(plain, before, "score-only scan in i32, {case}");
    if m == 0 {
        return;
    }
    for score_in in [end.score, end.score / 2, end.score + 1] {
        let before = before_k1::find_start(
            subject,
            pssm(rows),
            gap_open,
            gap_extend,
            end.match_end,
            end.query_end,
            score_in,
            forbidden,
        );
        let start = smith_waterman_find_start(
            subject,
            pssm(rows),
            gap_open,
            gap_extend,
            end.match_end,
            end.query_end,
            score_in,
            forbidden,
            scratch,
        );
        assert_eq!(start, before, "find-start scan to {score_in}, {case}");
        let plain = find_start_scan::<i32, _>(
            subject,
            pssm(rows),
            gap_open,
            gap_extend,
            end.match_end,
            end.query_end,
            score_in,
            forbidden,
            scratch,
        );
        assert_eq!(
            plain, before,
            "find-start scan in i32 to {score_in}, {case}"
        );
    }
}

// The cell that carries the gap along the row alone (`cell`) and the two cells of each pass give
// every value of the kernel before it (NCBI's order of the cell's terms, `before_k1`): short
// windows of every length up to 17 (odd and even, so the last single cell of both scans runs) with
// random forbidden ranges, square-matrix and PSSM rows, every gap cost of `GAP_COSTS` and random
// small ones; rows of few distinct scores, whose best cells tie; long windows with scores of a
// scaled matrix's range. One scratch serves every case, as in the round loop.
#[test]
fn the_k1_cell_gives_every_value_of_the_cell_before() {
    let mut random = XorShift(0x6b31_c0de_2026_1120);
    let mut scratch = SwScratch::new();
    for case in 0..6000 {
        let m = random.below(14) as usize;
        let n = random.below(18) as usize;
        let square = case % 2 == 0;
        // Few distinct scores (ties) in every third case.
        let range = if case % 3 == 0 {
            (-1, 2, 3)
        } else {
            (-9, 7, 1)
        };
        let rows = random_rows(&mut random, m, square, range);
        let subject: Vec<u8> = (0..n)
            .map(|_| random.below(BLASTAA_SIZE as u64) as u8)
            .collect();
        let gaps = if case % 4 == 0 {
            GAP_COSTS[(case / 4) % GAP_COSTS.len()]
        } else {
            (random.below(6) as i32 - 2, 1 + random.below(4) as i32)
        };
        let forbidden = if case % 5 < 2 {
            ForbiddenRanges::new()
        } else {
            random_ranges(&mut random, m, n)
        };
        let label = format!("case {case} gaps {gaps:?} m {m} n {n}");
        assert_same_as_before_k1(&subject, &rows, gaps, &forbidden, &mut scratch, &label);
    }
    for case in 0..24 {
        let m = 150 + random.below(400) as usize;
        let n = 150 + random.below(400) as usize;
        let rows = random_rows(&mut random, m, case % 2 == 0, (-4, 11, 32));
        let mut subject: Vec<u8> = (0..n)
            .map(|_| random.below(BLASTAA_SIZE as u64) as u8)
            .collect();
        // A stretch that scores well against the rows, so that the best cell is far from the ends.
        let stretch = m.min(n) / 3;
        for (offset, letter) in subject.iter_mut().skip(n / 4).take(stretch).enumerate() {
            let row = &rows[m / 4 + offset];
            let best = (0..BLASTAA_SIZE as u8)
                .max_by_key(|&l| row[usize::from(l)])
                .unwrap_or(1);
            if random.below(10) < 7 {
                *letter = best;
            }
        }
        let gaps = GAP_COSTS[case % GAP_COSTS.len()];
        let forbidden = if case % 3 == 0 {
            random_ranges(&mut random, m, n)
        } else {
            ForbiddenRanges::new()
        };
        let label = format!("long case {case} gaps {gaps:?} m {m} n {n}");
        assert_same_as_before_k1(&subject, &rows, gaps, &forbidden, &mut scratch, &label);
    }
}

// A row whose best score ties in many cells: both scans keep the cell that the kernel before them
// kept (the first of the score-only scan, the last new best of the find-start scan), at every
// parity of the tied cells' positions.
#[test]
fn tied_best_cells_stay_where_they_were() {
    let mut scratch = SwScratch::new();
    let rows = [row(&[1], 4, -4), row(&[1], 4, -4), row(&[2], 4, -4)];
    for n in 1..12 {
        for shift in 0..3 {
            // A at every third position from `shift`: many cells of the best score 4 (or 8, 12).
            let subject: Vec<u8> = (0..n)
                .map(|j| if (j + shift) % 3 == 0 { 1 } else { 2 })
                .collect();
            for gaps in [(0, 1), (11, 1), (-1, 1)] {
                let label = format!("n {n} shift {shift} gaps {gaps:?}");
                assert_same_as_before_k1(
                    &subject,
                    &rows,
                    gaps,
                    &ForbiddenRanges::new(),
                    &mut scratch,
                    &label,
                );
            }
        }
    }
}

// The negated gap costs are the costs' negations (`opaque` changes no value), and a row starts
// with NCBI's first gap along the row: `-max(open, 0)` plus the row's step is `-(open + extend)`.
#[test]
fn the_cells_costs_are_the_gap_costs() {
    for (open, extend) in GAP_COSTS {
        let costs = CellCosts::<i32>::new(open, extend);
        assert_eq!(costs.open_extend, -(open + extend));
        assert_eq!(costs.extend, -extend);
        assert_eq!(costs.row_extend, -(extend + open.min(0)));
        assert_eq!(costs.row_start + costs.row_extend, -(open + extend));
        assert_eq!(opaque(open), open);
    }
}

// `cmov_max` is `max` (a conditional move on x86-64), at the ends of the range too.
#[test]
fn the_conditional_move_is_the_maximum() {
    let values = [
        i32::MIN,
        i32::MIN + 1,
        -32768,
        -385,
        -1,
        0,
        1,
        384,
        i32::MAX - 1,
        i32::MAX,
    ];
    for &a in &values {
        for &b in &values {
            assert_eq!(cmov_max(a, b), a.max(b), "{a} {b}");
        }
    }
}

// A forbidden cell reads `i32::MIN` (`FORBIDDEN_LETTER`'s slot), whose diagonal floors at 0 as
// NCBI's `COMPO_SCORE_MIN` does for every column score, and a scan with forbidden ranges leaves
// the scratch's letters as the subject's, for the next scan of the round loop.
#[test]
fn forbidden_cells_floor_at_zero_and_leave_the_letters() {
    let slots = ScanRow::new();
    assert_eq!(slots.0[usize::from(FORBIDDEN_LETTER)], i32::MIN);
    for prev in [0, 1, 32767, 1 << 30, i32::MAX] {
        assert_eq!((prev + i32::MIN).max(0), COMPO_SCORE_MIN.max(0), "{prev}");
    }
    let rows: Vec<[i32; BLASTAA_SIZE]> = [1u8, 2, 3, 4, 5, 6]
        .iter()
        .map(|&letter| row(&[letter], 5, -3))
        .collect();
    let subject = [1u8, 2, 3, 4, 5, 6, 7, 1, 2, 3];
    let mut forbidden = ForbiddenRanges::new();
    forbidden.initialize(rows.len());
    forbidden.push(0, 3, 2, 4);
    forbidden.push(2, 6, -5, 30);
    let mut scratch = SwScratch::new();
    let end = smith_waterman_score_only(&subject, 6, pssm(&rows), 11, 1, &forbidden, &mut scratch);
    let expected: Vec<u8> = subject.iter().map(|&l| row_column(l) as u8).collect();
    assert_eq!(scratch.letters, expected);
    smith_waterman_find_start(
        &subject,
        pssm(&rows),
        11,
        1,
        end.match_end,
        end.query_end,
        end.score,
        &forbidden,
        &mut scratch,
    );
    assert_eq!(scratch.letters, expected);
}

// `Lane0`'s operations are `i32`'s (an addition that wraps, the signed maximum), at the ends of the
// range too, where the CPU has AVX2 (the scans that use `Lane0` run only there).
#[cfg(target_arch = "x86_64")]
#[test]
fn the_lane_operations_are_the_integer_operations() {
    if !std::is_x86_feature_detected!("avx2") {
        return;
    }
    let values = [
        i32::MIN,
        i32::MIN + 1,
        -32768,
        -385,
        -1,
        0,
        1,
        384,
        i32::MAX - 1,
        i32::MAX,
    ];
    for &a in &values {
        assert_eq!(Lane0::of(a).get(), a);
        for &b in &values {
            assert_eq!(Lane0::of(a).larger(Lane0::of(b)).get(), a.max(b), "{a} {b}");
            assert_eq!(
                Lane0::of(a).plus(Lane0::of(b)).get(),
                a.wrapping_add(b),
                "{a} {b}"
            );
        }
    }
}

// The scans read a letter's own column; a letter past NCBIstdaa fails a debug build (the tests),
// so an encoding change cannot read another column than NCBI's in silence.
#[test]
fn letters_read_their_own_column() {
    for letter in 0..BLASTAA_SIZE as u8 {
        assert_eq!(row_column(letter), usize::from(letter));
    }
}

#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "is not NCBIstdaa")]
fn a_letter_past_ncbistdaa_fails_a_debug_build() {
    row_column(BLASTAA_SIZE as u8);
}

/// A window length for the incremental scan's tests: often 0 to 5, otherwise up to `high` (with
/// up to 260 rows and columns, segments of 1 to 4 rows: a checkpoint every row below 72 rows; one
/// strip, `tile_shape`).
fn window_length(random: &mut XorShift, high: u64) -> usize {
    if random.below(4) == 0 {
        random.below(6) as usize
    } else {
        random.below(high + 1) as usize
    }
}

/// Tiles that a test forces on a window of `rows` by `columns` (`ScanRecord::resize_tiles`, which
/// the window's scans keep while the record fits it): segments of 1 to `rows` rows by strips of 1
/// to `columns` subject positions, often 1 to 8.
fn random_tiles(random: &mut XorShift, rows: usize, columns: usize) -> (usize, usize) {
    let step = 1 + random.below(rows.max(1) as u64) as usize;
    let widest = if random.below(2) == 0 {
        columns.clamp(1, 8)
    } else {
        columns.max(1)
    };
    (step, 1 + random.below(widest as u64) as usize)
}

/// A round's push as the round loop makes it after an alignment that ends at `end`
/// (`ForbiddenRanges::push`: query positions `[q0, q1)`, subject positions `[s0, s1]`), or now
/// and then a range overlapping, next to or holding no query position of an earlier one.
fn round_push(random: &mut XorShift, m: usize, n: usize, end: SwEnd, last: (i32, i32)) -> [i32; 4] {
    let (m, n) = (m as i32, n as i32);
    let q1 = (end.query_end as i32 + 1).min(m);
    let s1 = end.match_end as i32;
    let (q0, q1) = match random.below(8) {
        // Next to the earlier range, above or below it.
        0 => (last.1, (last.1 + 1 + random.below(4) as i32).min(m)),
        1 => ((last.0 - 1 - random.below(4) as i32).max(0), last.0),
        // Within the earlier range again.
        2 => (last.0, last.1),
        // No query position.
        3 => (q1, q1),
        _ => ((q1 - 1 - random.below(q1 as u64 + 1) as i32).max(0), q1),
    };
    let s0 = (s1 - random.below(n as u64 / 2 + 2) as i32).max(-1);
    [q0, q1.max(q0), s0, s1]
}

// The recording scan of the changed tiles only (the round loop's scans after the first of a window
// that can scan again) gives the scan of every row that records nothing
// (`smith_waterman_score_only`, the one `LOSAT_X_SWINC=0` runs) in every round of random windows,
// and its tile bests, recorded columns (decoded) and cuts are those of the recording scan of every
// tile: with the round loop's pushes, ranges that overlap, adjoin or hold no row, scores of few
// values for ties, and one scratch across windows of every size, whose buffers keep the values of
// larger windows past the live one's; on small windows the result is also NCBI's whole-matrix
// recurrence's. Windows 0 to 1499 have up to 260 rows and columns (steps 1 to 4), the next
// `WIDE` 300 to 1,500 rows and 1,000 to 4,000 columns (steps 13 to 125), and the last `ESCAPING`
// scores scaled by 1,000 and gap openings of 70,000 or more, so that column 0 of every checkpoint
// is kept whole (its score at least 0, its gap score at most 3,000 - (open + extend)). Every odd
// window scans in tiles that the test forces (`random_tiles`: strips of 1 subject position up to
// the window's width, segments of 1 row up to its height), the others on the record's law (one
// strip). Both cell types (`Lane0` on a CPU with AVX2, `i32`) scan, the scans after a window's
// first compute fewer cells than the scans of every row, and some of them keep tiles below the
// changed rows or right of the changed columns.
#[test]
fn the_incremental_scan_equals_the_full_scan_in_every_round() {
    const SMALL: usize = 1500;
    const WIDE: usize = 8;
    const ESCAPING: usize = 150;
    let mut random = XorShift(0x5717_1c00_dead_beef);
    let (mut auto_scratch, mut lanes_scratch, mut full_scratch, mut plain_scratch) = (
        SwScratch::new(),
        SwScratch::new(),
        SwScratch::new(),
        SwScratch::new(),
    );
    let (mut later_scans, mut scans, mut tiled_scans) = (0, 0, 0);
    let (mut later_cells, mut later_full_cells, mut early_stops) = (0, 0, 0);
    let mut escaping_checkpoints = 0;
    for window in 0..SMALL + WIDE + ESCAPING {
        let (wide, escaping) = (window >= SMALL, window >= SMALL + WIDE);
        let (m, n) = if wide && !escaping {
            (
                300 + random.below(1201) as usize,
                1000 + random.below(3001) as usize,
            )
        } else {
            (
                window_length(&mut random, 260),
                window_length(&mut random, 260),
            )
        };
        let (gap_open, gap_extend) = if escaping {
            (
                70_000 + random.below(30_001) as i32,
                1 + random.below(1000) as i32,
            )
        } else {
            GAP_COSTS[window % 6]
        };
        let alphabet = 1 + random.below(3) as u8;
        let subject: Vec<u8> = (0..n)
            .map(|_| 1 + random.below(alphabet.into()) as u8)
            .collect();
        let scores = if escaping {
            (-3, 3, 1000)
        } else if window % 2 == 0 {
            (-1, 2, 1)
        } else {
            (-3, 3, 2)
        };
        let rows = random_rows(&mut random, m, window % 3 == 0, scores);
        // The round loop ends each window's record (`ScanRecord::finish`); the tiles forced here
        // are kept by the window's scans, which find the record fitting it.
        let tiles = (window % 2 == 1).then(|| random_tiles(&mut random, m, n));
        for scratch in [&mut auto_scratch, &mut lanes_scratch, &mut full_scratch] {
            scratch.record.finish();
            if let Some((step, strip)) = tiles {
                scratch.record.resize_tiles(m, n, step, strip);
            }
        }
        let (step, strip) = tiles.unwrap_or_else(|| tile_shape(m, n));
        let mut incremental = [ForbiddenRanges::new(), ForbiddenRanges::new()];
        let mut full = ForbiddenRanges::new();
        for forbidden in incremental.iter_mut().chain([&mut full]) {
            forbidden.initialize(m);
            forbidden.clear();
        }
        let mut last = (0, 0);
        for round in 0..1 + random.below(9) {
            if round > 0 {
                assert_ne!(incremental[0].changed, ChangedCells::ALL);
                later_scans += 1;
            }
            scans += 1;
            // The row the scan starts at, the first of the segment of the first changed row (none
            // changed: no row).
            let changed = incremental[0].changed;
            let start = (changed.rows.first < m).then_some(changed.rows.first / step * step);
            let (auto, auto_cells) = smith_waterman_score_only_recorded(
                &subject,
                m,
                pssm(&rows),
                gap_open,
                gap_extend,
                &incremental[0],
                &mut auto_scratch,
            );
            let (lanes, lanes_cells) = recorded_scan::<i32, _>(
                &subject,
                m,
                pssm(&rows),
                gap_open,
                gap_extend,
                &incremental[1],
                &mut lanes_scratch,
            );
            // `full` is never `scanned`: every cell changed at every scan.
            let (full_end, full_cells) = smith_waterman_score_only_recorded(
                &subject,
                m,
                pssm(&rows),
                gap_open,
                gap_extend,
                &full,
                &mut full_scratch,
            );
            let every_row = smith_waterman_score_only(
                &subject,
                m,
                pssm(&rows),
                gap_open,
                gap_extend,
                &full,
                &mut plain_scratch,
            );
            let context =
                format!("window {window} m {m} n {n} tiles {step} x {strip} round {round}");
            assert_eq!(auto, every_row, "{context}");
            assert_eq!(lanes, every_row, "{context}");
            assert_eq!(full_end, every_row, "{context}");
            assert_eq!(full_cells, m * n, "{context}");
            assert_eq!(auto_cells, lanes_cells, "{context}");
            assert!(auto_cells <= m * n, "{context}: {auto_cells} cells");
            if round > 0 {
                later_cells += auto_cells;
                later_full_cells += m * n;
                // Fewer cells than from the start's segment to the window's end: the scan kept
                // tiles whose inputs equal the recorded ones.
                if start.is_some_and(|start| auto_cells < (m - start) * n) {
                    early_stops += 1;
                }
            }
            let full_record = &full_scratch.record;
            assert_eq!(
                (full_record.step, full_record.strip),
                (step, strip),
                "{context}"
            );
            if full_record.strips > 1 {
                tiled_scans += 1;
            }
            for scratch in [&auto_scratch, &lanes_scratch] {
                assert_same_record(&scratch.record, full_record, &context);
            }
            if escaping && n > 0 {
                let checkpoints = recorded_columns(full_record);
                for (checkpoint, columns) in checkpoints.iter().enumerate() {
                    // Column 0 of the checkpoint, the first of its first strip, is kept whole.
                    assert_eq!(
                        full_record.escapes[checkpoint * full_record.strips].first(),
                        columns.first(),
                        "{context} checkpoint {checkpoint}"
                    );
                }
                escaping_checkpoints += checkpoints.len();
            }
            if m * n <= 2500 {
                let forbidden = |i: usize, j: usize| {
                    full.at(i)
                        .iter()
                        .any(|&(a, b)| a <= j as i32 && j as i32 <= b)
                };
                let (score, match_end, query_end) =
                    reference_score_only(&subject, &rows, gap_open, gap_extend, &forbidden);
                assert_eq!(
                    (score, match_end, query_end),
                    (auto.score, auto.match_end, auto.query_end),
                    "{context}"
                );
            }
            for forbidden in &mut incremental {
                forbidden.scanned();
            }
            if every_row.score <= 0 {
                break;
            }
            let [q0, q1, s0, s1] = round_push(&mut random, m, n, every_row, last);
            last = (q0, q1);
            for forbidden in incremental.iter_mut().chain([&mut full]) {
                forbidden.push(q0, q1, s0, s1);
            }
        }
    }
    // Most windows had rounds after their first, which scan from the record and so compute fewer
    // cells than the scans of every row.
    assert!(later_scans > 1000, "{later_scans} of {scans} scans");
    assert!(
        tiled_scans > 1000,
        "{tiled_scans} of {scans} scans in strips"
    );
    assert!(
        later_cells < later_full_cells,
        "{later_cells} of {later_full_cells} cells after the first rounds"
    );
    assert!(
        early_stops > 0,
        "{early_stops} of {later_scans} later scans kept tiles past the changed ones"
    );
    assert!(escaping_checkpoints > 0);
}

/// Asserts that `record` holds for its window what `full`, the record of scans of every tile of
/// the same window, holds: the same tiles, tile bests, checkpoints (decoded) and cuts.
fn assert_same_record(record: &ScanRecord, full: &ScanRecord, context: &str) {
    let shape = |record: &ScanRecord| {
        (
            record.rows,
            record.columns,
            record.step,
            record.strip,
            record.segments,
            record.strips,
        )
    };
    assert_eq!(shape(record), shape(full), "{context}");
    let tiles = |record: &ScanRecord| {
        (0..record.segments * record.strips)
            .map(|tile| record.tile_best(tile))
            .collect::<Vec<_>>()
    };
    assert_eq!(tiles(record), tiles(full), "{context}");
    assert_eq!(
        recorded_columns(record),
        recorded_columns(full),
        "{context}"
    );
    let words = |record: &ScanRecord, at: usize, len: usize| record.words[at..][..len].to_vec();
    let cuts = 3 * full.strips.saturating_sub(1) * full.rows;
    assert_eq!(
        words(record, record.cuts_at, cuts),
        words(full, full.cuts_at, cuts),
        "{context}"
    );
}

/// The columns of the checkpoints of the record's window, decoded strip by strip
/// (`ScanRecord::load`).
fn recorded_columns(record: &ScanRecord) -> Vec<Vec<SwGapInfo>> {
    (0..record.segments.saturating_sub(1))
        .map(|checkpoint| {
            let mut columns = vec![
                SwGapInfo {
                    no_gap: 0,
                    gap_exists: 0,
                };
                record.columns
            ];
            for (strip, strip_columns) in columns.chunks_mut(record.strip).enumerate() {
                record.load(checkpoint, strip, strip_columns);
            }
            columns
        })
        .collect()
}

/// The scans of a window's rounds on one scratch, with the scan of every tile (`full`, a scratch
/// whose ranges always changed everywhere) and the scan of every row beside each: the rounds'
/// ends, and the cells that the scans after the first computed.
struct WindowRounds {
    incremental: ForbiddenRanges,
    full: ForbiddenRanges,
    scratch: SwScratch,
    full_scratch: SwScratch,
    plain_scratch: SwScratch,
}

impl WindowRounds {
    fn new(m: usize) -> Self {
        let ranges = || {
            let mut forbidden = ForbiddenRanges::new();
            forbidden.initialize(m);
            forbidden.clear();
            forbidden
        };
        Self {
            incremental: ranges(),
            full: ranges(),
            scratch: SwScratch::new(),
            full_scratch: SwScratch::new(),
            plain_scratch: SwScratch::new(),
        }
    }

    /// One round's scan, checked against the scan of every row and the record of every tile: its
    /// end and the cells it computed.
    fn scan(
        &mut self,
        subject: &[u8],
        rows: &[[i32; BLASTAA_SIZE]],
        context: &str,
    ) -> (SwEnd, usize) {
        let m = rows.len();
        let (end, cells) = smith_waterman_score_only_recorded(
            subject,
            m,
            pssm(rows),
            11,
            1,
            &self.incremental,
            &mut self.scratch,
        );
        self.incremental.scanned();
        let (full_end, full_cells) = smith_waterman_score_only_recorded(
            subject,
            m,
            pssm(rows),
            11,
            1,
            &self.full,
            &mut self.full_scratch,
        );
        let every_row = smith_waterman_score_only(
            subject,
            m,
            pssm(rows),
            11,
            1,
            &self.full,
            &mut self.plain_scratch,
        );
        assert_eq!(end, every_row, "{context}");
        assert_eq!(full_end, every_row, "{context}");
        assert_eq!(full_cells, m * subject.len(), "{context}");
        assert_same_record(&self.scratch.record, &self.full_scratch.record, context);
        (end, cells)
    }

    fn push(&mut self, q0: i32, q1: i32, s0: i32, s1: i32) {
        self.incremental.push(q0, q1, s0, s1);
        self.full.push(q0, q1, s0, s1);
    }
}

// A window wider than 16,384 subject positions on the record's own law (40 rows by 70,000
// subject positions: 2 segments of 25 and 15 rows by 5 strips of 14,000 positions),
// through rounds whose pushes forbid each round's alignment (its last rows, a few subject
// positions up to its end): each scan's end, tile bests, checkpoints and cuts are those of the scan
// of every tile, and every scan after the first computes fewer cells than the rows from the first
// changed row's segment over every column, keeping the strips right of the changed columns.
#[test]
fn a_wide_window_scans_its_changed_tiles_only() {
    let (m, n) = (40, 70_000);
    let mut random = XorShift(0x7715_e5c0_0000_0001);
    let subject: Vec<u8> = (0..n).map(|_| 1 + random.below(4) as u8).collect();
    let rows = random_rows(&mut random, m, false, (-3, 2, 1));
    let mut rounds = WindowRounds::new(m);
    let (mut end, cells) = rounds.scan(&subject, &rows, "round 0");
    assert_eq!(cells, m * n);
    let record = &rounds.scratch.record;
    assert_eq!(
        (record.step, record.strip, record.segments, record.strips),
        (25, 14_000, 2, 5)
    );
    for round in 1..12 {
        assert!(end.score > 0, "round {round}");
        let (q1, s1) = (end.query_end as i32 + 1, end.match_end as i32);
        let (q0, s0) = (
            (q1 - 1 - random.below(6) as i32).max(0),
            (s1 - random.below(30) as i32).max(0),
        );
        rounds.push(q0, q1, s0, s1);
        let first_row = q0 as usize / 25 * 25;
        let context = format!("round {round}: push [{q0}, {q1}) x [{s0}, {s1}]");
        let (next, cells) = rounds.scan(&subject, &rows, &context);
        assert!(cells < (m - first_row) * n, "{context}: {cells} cells");
        end = next;
    }
}

// Two cells of the best score in different strips of a window on the record's law (6 rows by
// 70,000 subject positions: 2 segments of 5 and 1 rows by 5 strips of 14,000 positions): the scan
// ends at the first of them in the window's order (query positions, then subject positions)
// whichever strip holds it, as NCBI's scan of every row does (strict `>` from the first cell,
// smith_waterman.c:326-330), and so does a later scan that computes one of the strips again. A
// motif that query rows 0 to 3 match and one that rows 1 to 4 match, each of 4 letters of 5, both
// ending in segment 0 (rows 0 to 4): the first at subject position 30,000 (strip 2) ends at row 3,
// before the second at position 100 (strip 0), which ends at row 4 and whose tile comes first
// where the tile bests are combined, so that the rows decide (`TileBest::before`); placed the
// other way, the first still wins, at position 103. The first motif twice, at positions 30,000
// and 100, ends at row 3 in both strips: the first in subject order wins, at position 103.
// Forbidding the winner leaves the other.
#[test]
fn ties_across_strips_keep_the_first_cell_of_the_window() {
    // Rows 0 to 3 match the motif 1 2 3 4, rows 1 to 4 the motif 5 6 7 8, row 5 no letter; letter
    // 9 matches none.
    let rows = [
        row(&[1], 5, -10),
        row(&[2, 5], 5, -10),
        row(&[3, 6], 5, -10),
        row(&[4, 7], 5, -10),
        row(&[8], 5, -10),
        row(&[], 5, -10),
    ];
    for (motifs, first, other) in [
        ([(30_000, 1), (100, 5)], (3, 30_003), (4, 103)),
        ([(100, 1), (30_000, 5)], (3, 103), (4, 30_003)),
        ([(30_000, 1), (100, 1)], (3, 103), (3, 30_003)),
    ] {
        let mut subject = vec![9; 70_000];
        for (at, motif) in motifs {
            for k in 0..4 {
                subject[at + k] = motif + k as u8;
            }
        }
        let context = format!("motifs (position, first letter) {motifs:?}");
        let mut rounds = WindowRounds::new(rows.len());
        let (found, _) = rounds.scan(&subject, &rows, &context);
        let record = &rounds.scratch.record;
        assert_eq!(
            (record.step, record.strip, record.segments, record.strips),
            (5, 14_000, 2, 5),
            "{context}"
        );
        assert_eq!(
            (found.score, found.query_end, found.match_end),
            (20, first.0, first.1),
            "{context}"
        );
        // Forbid the winner's alignment (rows 0 to 3, the motif 1 2 3 4): the other one ends the
        // next scan.
        let at = first.1 as i32 - 3;
        rounds.push(0, 4, at, at + 3);
        let (found, cells) = rounds.scan(&subject, &rows, &context);
        assert_eq!(
            (found.score, found.query_end, found.match_end),
            (20, other.0, other.1),
            "{context}"
        );
        assert!(
            cells < rows.len() * subject.len(),
            "{context}: {cells} cells"
        );
    }
}

/// The words (`ScanRecord::words`) and the tile bests (`ScanRecord::bests`) of a window of `rows`
/// by `columns` in tiles of `step` by `strip`, at least as many tiles as the first form's segments,
/// the lengths that `ScanRecord::resize_tiles` gives them: coded columns, cuts with the top edge of
/// the strip after each and that strip's first score at each checkpoint, and three words for each
/// tile past the first form's segments; a best for each of those segments.
fn tiled_lengths(rows: usize, columns: usize, step: usize, strip: usize) -> (usize, usize) {
    let (segments, strips) = (rows.div_ceil(step), columns.div_ceil(strip));
    let checkpoints = segments.saturating_sub(1);
    let kept = rows.div_ceil(first_form_step(rows, columns));
    let words = checkpoints * columns
        + (3 * rows + 1 + checkpoints) * strips.saturating_sub(1)
        + 3 * (segments * strips - kept);
    (words, kept)
}

/// The bytes of the words and the tile bests of `tiled_lengths`.
fn tiled_bytes(rows: usize, columns: usize, step: usize, strip: usize) -> u64 {
    let (words, bests) = tiled_lengths(rows, columns, step, strip);
    (words * size_of::<u32>() + bests * size_of::<TileBest>()) as u64
}

/// The lists of escaped columns (`ScanRecord::escapes`) of the record of a window of `rows` by
/// `columns` in tiles of `step` by `strip`: one for each strip of each checkpoint.
fn tiled_lists(rows: usize, columns: usize, step: usize, strip: usize) -> usize {
    rows.div_ceil(step).saturating_sub(1) * columns.div_ceil(strip)
}

/// The rows of a segment of the record's first form (checkpoints alone, every column one strip),
/// as the record kept it before the tiles: `ceil(rows / (7 + ceil(16384 / columns)))`, at least 1.
fn first_form_step(rows: usize, columns: usize) -> usize {
    rows.div_ceil(7 + 16_384_usize.div_ceil(columns.max(1)))
        .max(1)
}

// The record's law (`tile_shape`) over a grid of windows (every number of rows up to 2,000, long
// queries and titin's length, by widths around 16,384, the edges of earlier laws at 18,724 and
// 131,072, the 8 strips at 114,688 and a 1.2 M subject): `record_bytes` is the bytes of the
// record's words; a window of at most 16,384 columns or of at most 1 row is the first form (one
// strip, its segments), and a window of 2 rows or more and more than `max(16384, 12 * rows)`
// columns never is; strips are of nearly equal width (the last narrower by the rounding), at most
// `max(16384, 12 * rows)` positions where there are 2 or more, and no more than strips of 16,384
// would make; the tiles are at least as many as the first form's segments, each of at most
// `u * strips` rows (`u` the first form's), and at most `strips - 1` more; and in every window the
// words and tile bests take no more bytes than the first form's, the words (with the tile bests
// past the first form's segments) no more than its coded columns, and the lists of escaped columns
// are no more than the first form's, nor the strips' first scores (`strips - 1` a checkpoint)
// more than 6.
// Named windows: titin x titin,
// a 400- and a 1-letter query against 1,201,040 letters, windows where earlier laws of this record
// kept more than the first form (34,350 x 20,000; 100,000 x 131,073; 400 x 17,000) and those of
// `a_thread_keeps_no_more_than_the_first_form_over_its_windows` (34,350 x 25,000 and 26,000).
#[test]
fn the_tile_law_bounds_the_record() {
    assert_eq!(
        (
            size_of::<CodedColumn>(),
            size_of::<TileBest>(),
            size_of::<CutCarry>(),
            size_of::<Triple>()
        ),
        (4, 12, 12, 12)
    );
    for columns in [
        1, 2, 30, 100, 2730, 2731, 16_383, 16_384, 16_385, 17_000, 18_724, 18_725, 20_000, 25_000,
        26_000, 34_350, 65_536, 70_000, 100_000, 114_688, 114_689, 131_072, 131_073, 1_201_040,
    ] {
        for rows in (0..=2000).chain([7_000, 20_000, 34_350, 100_000, 1_000_000]) {
            let (step, strip) = tile_shape(rows, columns);
            let (segments, strips) = (rows.div_ceil(step), columns.div_ceil(strip));
            let context = format!("{rows} x {columns}: tiles {step} x {strip}");
            assert!(step >= 1 && strip >= 1, "{context}");
            let bytes = record_bytes(rows, columns, step, strip);
            assert_eq!(bytes, tiled_bytes(rows, columns, step, strip), "{context}");
            let unit = first_form_step(rows, columns);
            let first_form = tiled_bytes(rows, columns, unit, columns);
            if columns <= 16_384 || rows <= 1 {
                assert_eq!((step, strips), (unit, 1), "{context}");
            } else if columns > 16_384.max(12 * rows) {
                assert!(strips >= 2, "{context}");
            }
            assert_eq!(strip, columns.div_ceil(strips), "{context}");
            assert!(strips == 1 || strip <= 16_384.max(12 * rows), "{context}");
            assert!(strips <= columns.div_ceil(16_384), "{context}");
            assert!(segments * strips >= rows.div_ceil(unit), "{context}");
            assert!(
                segments * strips < rows.div_ceil(unit) + strips,
                "{context}"
            );
            assert!(step.min(rows) <= unit * strips, "{context}");
            assert!(bytes <= first_form, "{context}: {bytes} > {first_form}");
            let (words, _) = tiled_lengths(rows, columns, step, strip);
            assert!(
                words <= tiled_lengths(rows, columns, unit, columns).0,
                "{context}"
            );
            assert!(segments.saturating_sub(1) * (strips - 1) <= 6, "{context}");
            assert!(
                tiled_lists(rows, columns, step, strip)
                    <= tiled_lists(rows, columns, unit, columns),
                "{context}"
            );
        }
    }
    for ((rows, columns), shape, first_form) in [
        ((34_350, 34_350), (8588, 17_175, 4, 2, 824_512), 961_896),
        ((400, 1_201_040), (400, 16_231, 1, 74, 351_580), 33_629_216),
        ((1, 1_201_040), (1, 1_201_040, 1, 1, 12), 12),
        ((34_350, 20_000), (4294, 20_000, 8, 1, 560_096), 560_096),
        (
            (100_000, 131_073),
            (25_000, 65_537, 4, 2, 2_772_988),
            3_670_140,
        ),
        ((400, 17_000), (100, 8500, 4, 2, 208_912), 476_096),
        ((34_350, 25_000), (4294, 25_000, 8, 1, 700_096), 700_096),
        ((34_350, 26_000), (8588, 13_000, 4, 2, 724_312), 728_096),
    ] {
        let mut record = ScanRecord::default();
        record.resize(rows, columns);
        assert_eq!(
            (
                record.step,
                record.strip,
                record.segments,
                record.strips,
                record.words.len() * size_of::<u32>() + record.bests.len() * size_of::<TileBest>()
            ),
            shape
        );
        let unit = first_form_step(rows, columns);
        assert_eq!(tiled_bytes(rows, columns, unit, columns), first_form);
    }
}

// One thread's record through a sequence of windows (one `ScanRecord`, as the thread's scratch
// keeps it, `finish` after each window), in use (the buffers' lengths, whose capacities
// `a_thread_keeps_the_first_forms_capacities_of_words_lists_and_tile_bests` tests): its words
// never take more than the first form's largest coded columns over the windows so far, its tile
// bests in their buffer never more than the first form's most segment bests, and its lists of
// escaped columns never more than the first form's most (the buffers that the first form kept,
// each at its largest). With the coded columns, the cuts and the tile bests each in a buffer of
// its own and the cuts and coded columns apart, a titin-length query against a subject of 25,000
// positions and then one of 26,000 used 1,112,296 bytes of them (the first window's checkpoints
// beside the second window's cuts), the first form 728,096; with the coded columns, the cuts and
// the strips' edges in one buffer, 724,216 and 96 of tile bests. A thread whose most tiles come
// from a window of several strips and its largest words from another (34,350 x 25,000, then 2 x
// 175,000: 11 tiles where the first form keeps 2 segment bests, and 8 for the first window) keeps
// the tile bests past the first form's segments among its words, as many bytes as the first form.
// Then random threads of 2 to 4 windows, queries of up to 6,000 positions against subjects of up
// to 120,000.
#[test]
fn a_thread_keeps_no_more_than_the_first_form_over_its_windows() {
    let named: [&[(usize, usize)]; 9] = [
        &[(34_350, 25_000), (34_350, 26_000)],
        &[(34_350, 26_000), (34_350, 25_000)],
        &[(34_350, 25_000), (34_350, 34_350)],
        &[(400, 16_384), (400, 16_400)],
        &[(1_365, 16_384), (1_365, 16_400)],
        &[(5_000, 16_384), (5_000, 17_000)],
        &[(100_000, 20_000), (20_000, 20_000)],
        &[(1, 1_201_040), (400, 16_384), (400, 1_201_040), (2, 70_000)],
        &[(34_350, 25_000), (2, 175_000)],
    ];
    let mut random = XorShift(0x0b2b_7e5d_0000_0011);
    let threads: Vec<Vec<(usize, usize)>> = (0..64)
        .map(|_| {
            (0..2 + random.below(3))
                .map(|_| (random.below(6_001) as usize, random.below(120_001) as usize))
                .collect()
        })
        .collect();
    for windows in named.into_iter().chain(threads.iter().map(Vec::as_slice)) {
        let mut record = ScanRecord::default();
        let (mut codes, mut bests, mut lists) = (0, 0, 0);
        for &(rows, columns) in windows {
            record.resize(rows, columns);
            let segments = rows.div_ceil(first_form_step(rows, columns));
            let checkpoints = segments.saturating_sub(1);
            codes = codes.max(checkpoints * columns);
            bests = bests.max(segments);
            lists = lists.max(checkpoints);
            let context = format!("{windows:?}: {rows} x {columns}");
            assert!(
                record.words.len() <= codes,
                "{context}: {} words, the first form {codes}",
                record.words.len()
            );
            assert!(
                record.bests.len() <= bests,
                "{context}: {} tile bests, the first form {bests}",
                record.bests.len()
            );
            assert!(record.escapes.len() <= lists, "{context}");
            record.finish();
        }
    }
    let thread = |windows: &[(usize, usize)]| {
        let mut record = ScanRecord::default();
        for &(rows, columns) in windows {
            record.resize(rows, columns);
            record.finish();
        }
        (
            record.words.len() * size_of::<u32>(),
            record.bests.len() * size_of::<TileBest>(),
        )
    };
    assert_eq!(thread(&[(34_350, 25_000), (34_350, 26_000)]), (724_216, 96));
    assert_eq!(thread(&[(34_350, 25_000), (2, 175_000)]), (700_000, 96));
}

/// The record of checkpoints alone (the record's first form), as the scan kept it before its
/// tiles: its segment bests, its coded columns and its lists, each grown at a window's first scan
/// to the window's (and kept for the thread's later windows).
#[derive(Default)]
struct FirstForm {
    bests: Vec<TileBest>,
    codes: Vec<u32>,
    lists: Vec<Vec<SwGapInfo>>,
}

impl FirstForm {
    /// Sizes the record for a window of `rows` by `columns`, as the scan did before its tiles.
    fn resize(&mut self, rows: usize, columns: usize) {
        let segments = rows.div_ceil(first_form_step(rows, columns));
        let checkpoints = segments.saturating_sub(1);
        if self.bests.len() < segments {
            self.bests.resize(segments, TileBest::default());
        }
        if self.codes.len() < checkpoints * columns {
            self.codes.resize(checkpoints * columns, 0);
        }
        if self.lists.len() < checkpoints {
            self.lists.resize_with(checkpoints, Vec::new);
        }
    }
}

// A thread whose windows are all of one strip (every window of at most 16,384 columns or of 1
// row, and others where `tile_shape` takes the first form) keeps exactly the buffers of the first
// form (`FirstForm`): its segment bests, its coded columns and its lists, grown at each window's
// first scan (`ScanRecord::resize_tiles`), and nothing else. After every window the lengths and
// capacities are the first form's, so the record makes allocations of the same sizes (the order of
// the three buffers' growth is the code's, not asserted here). The windows of
// a tblastn search (190 x 379, then 190 x 380: one buffer of coded columns and tile bests grew from
// 71,828 to 143,656 bytes, where the first form's coded columns grew from 71,252 to 142,504 bytes
// beside 576 bytes of segment bests), each window of a blastp search that lengthened a buffer of
// the first form, and random threads of up to 8 windows.
#[test]
fn a_thread_of_one_strip_windows_keeps_the_first_forms_buffers() {
    let window = |random: &mut XorShift| match random.below(4) {
        0 => (random.below(2) as usize, random.below(1_201_041) as usize),
        1 => [(34_350, 20_000), (34_350, 25_000), (100_000, 20_000)][random.below(3) as usize],
        _ => (random.below(6_001) as usize, random.below(16_385) as usize),
    };
    let mut random = XorShift(0x0b2b_7e5d_0000_0013);
    let threads: Vec<Vec<(usize, usize)>> = (0..256)
        .map(|_| {
            (0..1 + random.below(8))
                .map(|_| window(&mut random))
                .collect()
        })
        .collect();
    let named: [&[(usize, usize)]; 2] = [
        &[(190, 379), (190, 380)],
        &[
            (897, 788),
            (897, 514),
            (897, 815),
            (897, 1_041),
            (897, 88),
            (897, 2_345),
            (897, 4_023),
            (897, 6_062),
            (4_245, 87),
        ],
    ];
    let buffers = |bests: &Vec<TileBest>, words: &Vec<u32>, lists: &Vec<Vec<SwGapInfo>>| {
        [bests.len(), bests.capacity(), words.len(), words.capacity()]
            .into_iter()
            .chain([lists.len(), lists.capacity()])
            .collect::<Vec<_>>()
    };
    for windows in named.into_iter().chain(threads.iter().map(Vec::as_slice)) {
        let (mut record, mut first) = (ScanRecord::default(), FirstForm::default());
        for &(rows, columns) in windows {
            record.resize(rows, columns);
            first.resize(rows, columns);
            let context = format!("{windows:?}: {rows} x {columns}");
            assert!(record.strips <= 1, "{context}");
            assert_eq!(
                buffers(&record.bests, &record.words, &record.escapes),
                buffers(&first.bests, &first.codes, &first.lists),
                "{context}"
            );
            record.finish();
        }
        if windows == named[0] {
            assert_eq!((record.words.len(), record.bests.len()), (47 * 380, 48));
        }
    }
}

// A thread's record through windows of several strips and of one (`tile_shape`'s tiles) keeps
// the first form's capacities of the coded columns, of the lists and of the segment bests after
// every window: it reserves the first two before its words and lists grow
// (`ScanRecord::resize_tiles`) and grows its tile bests' buffer to the first form's segments, and
// none of the three is ever longer than the first form's, so they reallocate where the first
// form's did, to the same capacities. Without the reserve, a 5,000-position query against 16,385
// positions in 2 strips (64,156 words, where the first form kept 114,695 coded columns) and then
// against 7,250 in one strip (65,250 words) doubled its words to 128,312 (513,248 bytes, the first
// form's 458,780), and so did 3,000 x 16,385 then 3,000 x 6,500, 20,000 x 16,385 then 20,000 x
// 13,750 and titin x titin then 50,000 x 30,000. With a tile best for each tile in their own
// buffer, 400 x 1,201,040 kept 74 tile bests where the first form keeps 8 segment bests, and 1,000
// x 40,000 then 60,000 x 41,000 kept 9 against 8. Then random threads of 2 to 5 windows, one query
// in most of them (up to 6,000 or 40,000 positions), against subjects of up to 16,384, 16,385 to
// 80,000 or up to 200,000 positions.
#[test]
fn a_thread_keeps_the_first_forms_capacities_of_words_lists_and_tile_bests() {
    let named: [&[(usize, usize)]; 8] = [
        &[(5_000, 16_385), (5_000, 7_250)],
        &[(3_000, 16_385), (3_000, 6_500)],
        &[(20_000, 16_385), (20_000, 13_750)],
        &[(34_350, 34_350), (50_000, 30_000)],
        &[(34_350, 25_000), (34_350, 26_000)],
        &[
            (400, 1_201_040),
            (400, 16_384),
            (34_350, 25_000),
            (2, 175_000),
        ],
        &[(400, 1_201_040)],
        &[(1_000, 40_000), (60_000, 41_000)],
    ];
    let mut random = XorShift(0x0b2b_7e5d_0000_0014);
    let mut between = |low: u64, high: u64| (low + random.below(high - low + 1)) as usize;
    let threads: Vec<Vec<(usize, usize)>> = (0..128)
        .map(|_| {
            let longest = [6_000, 40_000][between(0, 1)];
            let query = between(1, longest);
            (0..between(2, 5))
                .map(|_| {
                    let rows = [query, query, between(1, 40_000)][between(0, 2)];
                    let (low, high) = [(1, 16_384), (16_385, 80_000), (1, 200_000)][between(0, 2)];
                    (rows, between(low, high))
                })
                .collect()
        })
        .collect();
    for windows in named.into_iter().chain(threads.iter().map(Vec::as_slice)) {
        let (mut record, mut first) = (ScanRecord::default(), FirstForm::default());
        for &(rows, columns) in windows {
            record.resize(rows, columns);
            first.resize(rows, columns);
            let context = format!("{windows:?}: {rows} x {columns}");
            assert_eq!(
                (
                    record.words.capacity(),
                    record.escapes.capacity(),
                    record.bests.capacity()
                ),
                (
                    first.codes.capacity(),
                    first.lists.capacity(),
                    first.bests.capacity()
                ),
                "{context}"
            );
            assert!(record.words.len() <= first.codes.len(), "{context}");
            assert!(record.escapes.len() <= first.lists.len(), "{context}");
            assert_eq!(record.bests.len(), first.bests.len(), "{context}");
            record.finish();
        }
    }
}

/// Random columns for the coding's test: scores at random, at `i32`'s ends, or the score before
/// them plus a step at or past the coding's reach (wrapping); gap scores the score minus a gap at
/// or past its reach, negative (above the score), or at random.
fn coding_columns(random: &mut XorShift, n: usize) -> Vec<SwGapInfo> {
    const STEPS: [i32; 12] = [
        0,
        1,
        -1,
        32_767,
        -32_767,
        32_768,
        -32_768,
        -32_769,
        65_536,
        i32::MAX,
        i32::MIN,
        -384,
    ];
    const GAPS: [i32; 9] = [0, 1, 65_535, 65_536, 65_537, -1, i32::MAX, i32::MIN, 384];
    let mut before = 0_i32;
    (0..n)
        .map(|_| {
            let no_gap = match random.below(4) {
                0 => random.next() as i32,
                1 => [0, -1, i32::MAX, i32::MIN][random.below(4) as usize],
                2 => before.wrapping_add(STEPS[random.below(12) as usize]),
                _ => before.wrapping_add(random.below(2001) as i32 - 1000),
            };
            let gap = match random.below(3) {
                0 => GAPS[random.below(9) as usize],
                1 => random.below(65_538) as i32,
                _ => random.next() as i32,
            };
            before = no_gap;
            SwGapInfo {
                no_gap,
                gap_exists: no_gap.wrapping_sub(gap),
            }
        })
        .collect()
}

// A checkpoint's columns come back from their codes and the columns kept whole exactly
// (`CodedColumn`, `ScanRecord::store`, `ScanRecord::load`): steps of -32,767 to 32,767 and gaps of
// 0 to 65,535 coded, the rest (`i16::MIN`'s step among them) kept whole, through `i32`'s wrap, from
// a score of 0 before the first column; and `store` tells equal columns from others, among them
// columns that differ only in a column kept whole or only in the order of the columns kept whole,
// with two checkpoints and with buffers that a larger window filled before.
#[test]
fn a_coded_checkpoint_round_trips_and_compares_exactly() {
    let column = |no_gap: i32, gap: i32| SwGapInfo {
        no_gap,
        gap_exists: no_gap.wrapping_sub(gap),
    };
    // (score before, score, gap, coded)
    for (before, no_gap, gap, coded) in [
        (0, 32_767, 0, true),
        (0, -32_767, 65_535, true),
        (0, -32_768, 0, false),
        (0, 32_768, 0, false),
        (1, -32_767, 0, false),
        (0, 0, 65_536, false),
        (0, 0, -1, false),
        (i32::MAX, i32::MIN, 0, true),
        (i32::MIN, i32::MAX, 65_535, true),
        (i32::MIN + 32_766, i32::MAX, 0, true),
        (i32::MIN + 32_767, i32::MAX, 0, false),
        (0, i32::MAX, 0, false),
        (i32::MIN, i32::MIN, i32::MIN, false),
    ] {
        let original = column(no_gap, gap);
        let code = CodedColumn::of(&original, before);
        let context = format!("{before} {no_gap} {gap}");
        assert_eq!(code != ESCAPED_COLUMN, coded, "{context}");
        if coded {
            assert_eq!(code.column(before), original, "{context}");
        }
    }
    let mut random = XorShift(0xc0de_0c01_0000_5eed);
    let mut record = ScanRecord::default();
    let (mut coded, mut escaped) = (0, 0);
    for case in 0..3000 {
        let n = 1 + random.below(40) as usize;
        // 3 rows: a checkpoint after each of the first two (segments of 1 row, `tile_shape`).
        record.resize(3, n);
        assert_eq!((record.segments, record.strips), (3, 1));
        let first = coding_columns(&mut random, n);
        let mut before = 0;
        for column in &first {
            if CodedColumn::of(column, before) == ESCAPED_COLUMN {
                escaped += 1;
            } else {
                coded += 1;
            }
            before = column.no_gap;
        }
        let mut second = first.clone();
        match random.below(5) {
            0 => {}
            1 => {
                let j = random.below(n as u64) as usize;
                second[j].gap_exists = second[j].gap_exists.wrapping_add(1);
            }
            2 => {
                let j = random.below(n as u64) as usize;
                second[j].no_gap = second[j].no_gap.wrapping_sub(1);
            }
            3 => {
                second.swap(
                    random.below(n as u64) as usize,
                    random.below(n as u64) as usize,
                );
            }
            _ => {
                let j = random.below(n as u64) as usize;
                second[j] = coding_columns(&mut random, 1)[0];
            }
        }
        let context = format!("case {case}");
        let load = |record: &ScanRecord, checkpoint: usize| {
            let mut columns = vec![column(0, 0); n];
            record.load(checkpoint, 0, &mut columns);
            columns
        };
        // The first store after `resize` compares with an earlier window's values: not read.
        let _ = record.store(0, 0, &first);
        assert_eq!(load(&record, 0), first, "{context}");
        assert!(record.store(0, 0, &first), "{context}");
        let _ = record.store(1, 0, &first);
        assert_eq!(record.store(0, 0, &second), first == second, "{context}");
        assert_eq!(load(&record, 0), second, "{context}");
        assert_eq!(load(&record, 1), first, "{context}");
        assert!(record.store(1, 0, &first), "{context}");
        assert_eq!(record.store(1, 0, &second), first == second, "{context}");
        assert!(record.store(0, 0, &second), "{context}");
        // In strips (the first coded from a score of 0, each later one from its first column's
        // score, kept in a word; escaped columns listed strip by strip): the checkpoints come
        // back strip by strip, and `store` compares each strip with its own.
        let strip = 1 + random.below(n as u64) as usize;
        record.resize_tiles(3, n, 1, strip);
        let strips = |columns: &[SwGapInfo]| {
            columns
                .chunks(strip)
                .map(<[SwGapInfo]>::to_vec)
                .collect::<Vec<_>>()
        };
        let (first_strips, second_strips) = (strips(&first), strips(&second));
        for (k, (first_strip, second_strip)) in first_strips.iter().zip(&second_strips).enumerate()
        {
            let _ = record.store(0, k, first_strip);
            let _ = record.store(1, k, second_strip);
        }
        for (k, (first_strip, second_strip)) in first_strips.iter().zip(&second_strips).enumerate()
        {
            assert_eq!(
                record.store(0, k, second_strip),
                first_strip == second_strip,
                "{context} strip {k}"
            );
            assert!(record.store(1, k, second_strip), "{context} strip {k}");
        }
        for checkpoint in 0..2 {
            let mut columns = vec![column(0, 0); n];
            for (k, strip_columns) in columns.chunks_mut(strip).enumerate() {
                record.load(checkpoint, k, strip_columns);
            }
            assert_eq!(
                columns, second,
                "{context} strip {strip} checkpoint {checkpoint}"
            );
        }
    }
    assert!(
        coded > 1000 && escaped > 1000,
        "{coded} coded, {escaped} kept whole"
    );
    // Equal codes: two columns kept whole at the same places, of the same scores, that differ in
    // a gap score only, and then only in their order.
    let (x, y) = (column(100_000, 100_000), column(100_000, 99_999));
    let first = [column(0, 0), x, y, column(100_000, 0)];
    let gap_only = [column(0, 0), x, column(100_000, 99_998), column(100_000, 0)];
    let order_only = [column(0, 0), y, x, column(100_000, 0)];
    for second in [gap_only, order_only] {
        record.resize(3, 4);
        let _ = record.store(0, 0, &first);
        let _ = record.store(1, 0, &first);
        let codes = record.words[..4].to_vec();
        assert_eq!(record.escapes[0], [x, y]);
        assert!(!record.store(1, 0, &second));
        assert_eq!(record.words[4..8], codes[..]);
        assert!(record.store(0, 0, &first));
        assert!(record.store(1, 0, &second));
        assert!(!record.store(1, 0, &first));
    }
}

// A strip past the first codes its first column from that column's own score, which the record
// keeps in a word (`ScanRecord::store`), and every other column from the column before it, so a
// checkpoint keeps whole exactly the columns that the first form (one strip, its first column
// coded from 0) keeps whole: here those of a gap of 70,000, and no strip's first column, though
// the scores pass 32,767 from column 2,979 on (coded from 0, as the strips' first columns were
// before, those would not fit). Strips of 1 to 6,000 columns (6,000: the first form's one strip),
// one record through them. Columns each one higher in score and in gap score have the same codes
// in a strip past the first; `store` tells them apart by the kept score (and by the columns kept
// whole, in a strip that has one), and `load` gives the columns back.
#[test]
fn a_strips_first_column_is_kept_whole_only_where_the_first_form_kept_it() {
    let n = 6_000;
    let columns: Vec<SwGapInfo> = (0..n)
        .map(|j| {
            let no_gap = 11 * j as i32;
            let gap = if j % 7 == 3 { 70_000 } else { 12 };
            SwGapInfo {
                no_gap,
                gap_exists: no_gap - gap,
            }
        })
        .collect();
    let higher: Vec<SwGapInfo> = columns
        .iter()
        .map(|column| SwGapInfo {
            no_gap: column.no_gap + 1,
            gap_exists: column.gap_exists + 1,
        })
        .collect();
    let kept_whole_by_first_form = |j: usize| {
        let before = j.checked_sub(1).map_or(0, |j| columns[j].no_gap);
        CodedColumn::of(&columns[j], before) == ESCAPED_COLUMN
    };
    assert_eq!(CodedColumn::of(&columns[3_000], 0), ESCAPED_COLUMN);
    assert_eq!((0..n).filter(|&j| kept_whole_by_first_form(j)).count(), 857);
    let mut record = ScanRecord::default();
    for strip in [1, 2, 3, 1_000, 2_999, 6_000] {
        record.resize_tiles(3, n, 1, strip);
        assert_eq!((record.segments, record.strips), (3, n.div_ceil(strip)));
        for checkpoint in 0..2 {
            for (k, (part, higher_part)) in
                columns.chunks(strip).zip(higher.chunks(strip)).enumerate()
            {
                let context = format!("strips of {strip}: checkpoint {checkpoint}, strip {k}");
                // The first store after `resize_tiles` compares with an earlier window's values.
                let _ = record.store(checkpoint, k, higher_part);
                assert!(!record.store(checkpoint, k, part), "{context}");
                assert!(record.store(checkpoint, k, part), "{context}");
                let kept_whole: Vec<SwGapInfo> = (k * strip..k * strip + part.len())
                    .filter(|&j| kept_whole_by_first_form(j))
                    .map(|j| columns[j])
                    .collect();
                assert_eq!(
                    record.escapes[checkpoint * record.strips + k],
                    kept_whole,
                    "{context}"
                );
            }
        }
        for checkpoint in 0..2 {
            let mut loaded = vec![
                SwGapInfo {
                    no_gap: 0,
                    gap_exists: 0,
                };
                n
            ];
            for (k, part) in loaded.chunks_mut(strip).enumerate() {
                record.load(checkpoint, k, part);
            }
            assert!(
                loaded == columns,
                "strips of {strip}: checkpoint {checkpoint}"
            );
        }
    }
}

// The count of the tile bests in their own buffer (`ScanRecord::kept`, a `u16`) sits beside the
// top edge of strip 0 (`ScanRecord::first_top`, a `u16`), in the 4 bytes that `first_top` took
// alone before it (a `u32`), so the record, inline in each thread's scratch, is no larger for it
// on every target: 168 bytes on a 64-bit one, 84 on a 32-bit one (the Web's wasm32). Constants,
// so that every build of the lib tests checks them, the wasm32 one of the Web API tests in CI too.
#[test]
fn the_record_is_no_larger_for_its_count_of_tile_bests() {
    #[cfg(target_pointer_width = "64")]
    const _: () = assert!(size_of::<ScanRecord>() == 168);
    #[cfg(target_pointer_width = "32")]
    const _: () = assert!(size_of::<ScanRecord>() == 84);
}

/// The round loop of a window with the scans of every row (NCBI's loop, redo_alignment.c:1438-1529,
/// for windows whose cutoff score is above 0): the alignments' ends and scores, the traceback
/// giving the cells from the start to the end.
fn rounds_of_every_row(
    subject: &[u8],
    rows: &[[i32; BLASTAA_SIZE]],
    (gap_open, gap_extend): (i32, i32),
    cutoff: i32,
    hspcnt: usize,
) -> Vec<SwAlignment> {
    let mut forbidden = ForbiddenRanges::new();
    forbidden.initialize(rows.len());
    let mut alignments = Vec::new();
    loop {
        let end = smith_waterman_score_only(
            subject,
            rows.len(),
            pssm(rows),
            gap_open,
            gap_extend,
            &forbidden,
            &mut SwScratch::new(),
        );
        if end.score < cutoff {
            break;
        }
        let start = smith_waterman_find_start(
            subject,
            pssm(rows),
            gap_open,
            gap_extend,
            end.match_end,
            end.query_end,
            end.score,
            &forbidden,
            &mut SwScratch::new(),
        );
        let (query_start, match_start) = (start.query_start as i32, start.match_start as i32);
        let (query_end, match_end) = (end.query_end as i32 + 1, end.match_end as i32 + 1);
        alignments.push(SwAlignment {
            score: end.score,
            query_start,
            query_end,
            match_start,
            match_end,
            edit_script: vec![crate::common::GapEditOp::Sub(1)],
        });
        if hspcnt <= 1 {
            break;
        }
        forbidden.push(query_start, query_end, match_start, match_end);
    }
    alignments
}

// A window resumed after its first round (`smith_waterman_redo_window_from` with that round's
// end) has nothing of its own recorded, so its next scan computes every row: its alignments are
// those of the loop with the scans of every row, even right after another window of the same size
// several rounds deep, as are those of the window scanned from its first round. A window of one
// HSP (every third) makes one round with the scan of every row that records nothing. The loop
// ends each window's record at its end (no window with a row fits it) and keeps its memory.
#[test]
fn a_resumed_first_round_scans_every_row_next() {
    let mut random = XorShift(0x0e50_0000_7357);
    let mut rounds = SwRounds::default();
    // Whether a window has recorded its scans: from then on the scratch keeps a record's memory.
    let mut recorded = false;
    for window in 0..300 {
        let m = 1 + window_length(&mut random, 70);
        let n = 1 + window_length(&mut random, 70);
        let costs = GAP_COSTS[4 + window % 2];
        let alphabet = 1 + random.below(3) as u8;
        let letters = |random: &mut XorShift| -> Vec<u8> {
            (0..n)
                .map(|_| 1 + random.below(alphabet.into()) as u8)
                .collect()
        };
        let (subject, other_subject) = (letters(&mut random), letters(&mut random));
        // Scores below 0 on average: local alignments, a few rounds each.
        let rows = random_rows(&mut random, m, false, (-3, 2, 1));
        let other_rows = random_rows(&mut random, m, false, (-3, 2, 1));
        let cutoff = 3 + random.below(6) as i32;
        let hspcnt = if window % 3 == 0 {
            1
        } else {
            2 + random.below(6) as usize
        };
        let expected = rounds_of_every_row(&subject, &rows, costs, cutoff, hspcnt);
        let redo = |subject: &[u8],
                    rows: &[[i32; BLASTAA_SIZE]],
                    resumed: Option<SwEnd>,
                    rounds: &mut SwRounds| {
            let mut from_sentinel = vec![0];
            from_sentinel.extend_from_slice(subject);
            let window = SwWindow {
                subject_from_sentinel: &from_sentinel,
                subject_length: n,
                query_length: m,
                // The round loop's row source is `Copy` (`pssm`'s type does not say so).
                rows: move |pos: usize| &rows[pos],
                gap_open: costs.0,
                gap_extend: costs.1,
                hspcnt,
            };
            smith_waterman_redo_window_from(
                &window,
                SwSignificance::CutoffScore(cutoff),
                true,
                resumed,
                |_, _| true,
                |(query_start, query_end), (match_start, match_end), score| SwXdropTraceback {
                    query_extent: (query_end - query_start + 1) as i32,
                    match_extent: (match_end - match_start + 1) as i32,
                    score,
                    edit_script: vec![crate::common::GapEditOp::Sub(1)],
                },
                rounds,
            )
        };
        recorded |= hspcnt > 1 && x_swinc();
        let finished = |rounds: &SwRounds| {
            let record = &rounds.scan.record;
            record.rows == 0 && record.columns == 0 && (!recorded || record.bests.capacity() > 0)
        };
        let expected = SwWindowRedo::Alignments(expected);
        assert_eq!(
            redo(&subject, &rows, None, &mut rounds),
            expected,
            "window {window}"
        );
        assert!(finished(&rounds), "window {window}");
        let first = smith_waterman_score_only(
            &subject,
            m,
            pssm(&rows),
            costs.0,
            costs.1,
            &{
                let mut forbidden = ForbiddenRanges::new();
                forbidden.initialize(m);
                forbidden
            },
            &mut SwScratch::new(),
        );
        if first.score < cutoff {
            continue;
        }
        // The scratch last scanned another window of the same size, several rounds deep.
        let _ = redo(&other_subject, &other_rows, None, &mut rounds);
        assert_eq!(
            redo(&subject, &rows, Some(first), &mut rounds),
            expected,
            "window {window}"
        );
        assert!(finished(&rounds), "window {window}");
    }
}
