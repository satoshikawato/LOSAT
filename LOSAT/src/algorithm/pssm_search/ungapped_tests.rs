use super::*;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::core::blast_util::BLASTAA_SIZE;

/// NCBI's PSSM extensions written as its statements are, on sums of 64 bits: what they give where
/// no sum leaves `Int4`, and the exact result where one does. `rows` are the rows of its loops'
/// bound (`query_size`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1157
pub(crate) mod exact {
    use super::*;

    type Rows = [[i32; BLASTAA_SIZE]];

    fn cell(rows: &Rows, subject: &[u8], q: i32, s: i32) -> i64 {
        i64::from(rows[q as usize][usize::from(subject[s as usize])])
    }

    /// (maxscore, length, s_last_off)
    fn right(
        rows: &Rows,
        subject: &[u8],
        s_off: i32,
        q_off: i32,
        dropoff: i32,
        mut maxscore: i64,
    ) -> (i64, i32, i32) {
        let n = (subject.len() as i32 - s_off).min(rows.len() as i32 - q_off);
        let mut score = maxscore;
        let mut best_i = -1;
        let mut i = 0;
        while i < n {
            score += cell(rows, subject, q_off + i, s_off + i);
            if score > maxscore {
                maxscore = score;
                best_i = i;
            }
            if score <= 0 || (maxscore - score) >= i64::from(dropoff) {
                break;
            }
            i += 1;
        }
        (maxscore, best_i + 1, s_off + i)
    }

    /// (maxscore, length)
    fn left(
        rows: &Rows,
        subject: &[u8],
        s_off: i32,
        q_off: i32,
        dropoff: i32,
        mut maxscore: i64,
    ) -> (i64, i32) {
        let n = s_off.min(q_off);
        let mut best_i = n + 1;
        let mut score = maxscore;
        let mut i = n;
        while i >= 0 {
            score += cell(rows, subject, q_off - n + i, s_off - n + i);
            if score > maxscore {
                maxscore = score;
                best_i = i;
            }
            if (maxscore - score) >= i64::from(dropoff) {
                break;
            }
            i -= 1;
        }
        (maxscore, n - best_i + 1)
    }

    fn int4(score: i64) -> i32 {
        i32::try_from(score).unwrap_or(i32::MAX)
    }

    pub(crate) fn two_hit(
        rows: &Rows,
        subject: &[u8],
        s_left_off: i32,
        mut s_right_off: i32,
        mut q_right_off: i32,
        dropoff: i32,
        word_size: i32,
    ) -> BlastpTwoHitUngappedResult {
        let (mut left_score, mut score, mut right_d) = (0i64, 0i64, 0);
        for i in 0..word_size {
            score += cell(rows, subject, q_right_off + i, s_right_off + i);
            if score > left_score {
                left_score = score;
                right_d = i + 1;
            }
        }
        q_right_off += right_d;
        s_right_off += right_d;
        let (mut right_score, mut right_d, mut right_extend) = (0i64, 0, false);
        let mut s_last_off = s_right_off;
        let (left_score, left_d) =
            left(rows, subject, s_right_off - 1, q_right_off - 1, dropoff, 0);
        if left_d >= (s_right_off - s_left_off) {
            right_extend = true;
            (right_score, right_d, s_last_off) =
                right(rows, subject, s_right_off, q_right_off, dropoff, left_score);
        }
        BlastpTwoHitUngappedResult {
            ungapped_data: BlastpUngappedData {
                q_start: q_right_off - left_d,
                s_start: s_right_off - left_d,
                length: left_d + right_d,
                score: int4(left_score.max(right_score)),
            },
            right_extend,
            s_last_off,
        }
    }

    pub(crate) fn one_hit(
        rows: &Rows,
        subject: &[u8],
        s_off: i32,
        q_off: i32,
        dropoff: i32,
        word_size: i32,
    ) -> BlastpOneHitUngappedResult {
        let (mut score, mut sum) = (0i64, 0i64);
        let (mut q_left_off, mut q_right_off, mut q_best_left_off) =
            (q_off, q_off + word_size, q_off);
        for i in 0..word_size {
            sum += cell(rows, subject, q_off + i, s_off + i);
            if sum > score {
                score = sum;
                q_best_left_off = q_left_off;
                q_right_off = q_off + i;
            } else if sum <= 0 {
                sum = 0;
                q_left_off = q_off + i + 1;
            }
        }
        let init_hit_width = q_right_off - q_left_off + 1;
        let q_left_off = q_best_left_off;
        let s_left_off = q_left_off + (s_off - q_off);
        let s_right_off = q_right_off + (s_off - q_off);
        let (score, left_disp) = left(
            rows,
            subject,
            s_left_off - 1,
            q_left_off - 1,
            dropoff,
            score,
        );
        let (score, right_disp, s_last_off) = right(
            rows,
            subject,
            s_right_off + 1,
            q_right_off + 1,
            dropoff,
            score,
        );
        BlastpOneHitUngappedResult {
            ungapped_data: BlastpUngappedData {
                q_start: q_left_off - left_disp,
                s_start: s_left_off - left_disp,
                length: left_disp + right_disp + init_hit_width,
                score: int4(score),
            },
            s_last_off,
        }
    }
}

/// A small LCG (Numerical Recipes), enough to vary the draws.
pub(crate) struct Draws(pub(crate) u64);

impl Draws {
    pub(crate) fn next(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as u32
    }

    /// A value in `lo..=hi`.
    pub(crate) fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + (self.next() % (hi - lo + 1) as u32) as i32
    }

    /// A PSSM cell: mostly small, some NCBI sentinels (-32767) and some large scores, so a walk
    /// stops at every place. One in `huge` is anywhere near a limit of `Int4` or half of it (none
    /// for 0).
    pub(crate) fn cell(&mut self, huge: u32) -> i32 {
        if huge != 0 && self.next().is_multiple_of(huge) {
            let near = self.range(0, 40);
            return match self.next() % 5 {
                0 => i32::MAX - near,
                1 => i32::MIN + near,
                2 => i32::MAX / 2 - 20 + near,
                3 => i32::MIN / 2 - 20 + near,
                _ => (self.next() as i32) << 1,
            };
        }
        match self.next() % 32 {
            0 | 1 => -32767,
            2 => self.range(100, 1000),
            _ => self.range(-6, 6),
        }
    }
}

/// A PSSM of any scores, as a profile database's rows.
struct AnyRows<'a>(&'a QueryPssm);

impl PssmRows for AnyRows<'_> {
    const ANY_SCORE: bool = true;

    fn row(&self, pos: usize) -> &[i32; BLASTAA_SIZE] {
        self.0.row(pos)
    }

    fn len(&self) -> usize {
        self.0.len()
    }
}

/// The drop-offs of the random tests: every small one, and those up to the largest `Int4`.
pub(crate) const DROPOFFS: [i32; 15] = [
    i32::MIN,
    -1,
    0,
    1,
    2,
    3,
    5,
    7,
    11,
    16,
    30,
    1_000,
    i32::MAX / 4,
    i32::MAX - 1,
    i32::MAX,
];

// The extensions give NCBI's results on exact sums whatever the scores are, those near the limits
// of `Int4` included; a best score above `INT4_MAX` is `INT4_MAX`. Those of a query's PSSM, which
// are not checked, give them on ordinary scores.
#[test]
fn the_extensions_add_exact_sums_of_any_scores() {
    let mut draws = Draws(0x5eed_e8ac_7000_0001);
    let (mut above, mut wrapped) = (0, 0);
    for round in 0..120_000u32 {
        let rows_count = draws.range(4, 40) as usize;
        let huge = [0, 3, 12, 40][round as usize % 4];
        let rows: Vec<[i32; BLASTAA_SIZE]> = (0..rows_count)
            .map(|_| std::array::from_fn(|_| draws.cell(huge)))
            .collect();
        let subject: Vec<u8> = (0..draws.range(4, 40))
            .map(|_| draws.next() as u8 % BLASTAA_SIZE as u8)
            .collect();
        let word_size = draws.range(2, 4);
        let s_off = draws.range(0, subject.len() as i32 - word_size);
        let q_off = draws.range(0, rows_count as i32 - word_size);
        let first_end = draws.range(-4, s_off + 4);
        let dropoff = DROPOFFS[draws.next() as usize % DROPOFFS.len()];
        let case = format!(
            "round {round} s={s_off} q={q_off} first_end={first_end} x={dropoff} word={word_size}"
        );
        let pssm = QueryPssm::new(rows);
        let expected = exact::two_hit(
            &pssm.rows, &subject, first_end, s_off, q_off, dropoff, word_size,
        );
        let any = AnyRows(&pssm);
        assert_eq!(
            pssm_extend_two_hit(&any, &subject, first_end, s_off, q_off, dropoff, word_size),
            expected,
            "{case}"
        );
        let one_hit = exact::one_hit(&pssm.rows, &subject, s_off, q_off, dropoff, word_size);
        assert_eq!(
            pssm_extend_one_hit(&any, &subject, s_off, q_off, dropoff, word_size),
            one_hit,
            "one hit, {case}"
        );
        if huge == 0 {
            assert_eq!(
                pssm_extend_two_hit(&pssm, &subject, first_end, s_off, q_off, dropoff, word_size),
                expected,
                "a query's PSSM, {case}"
            );
            assert_eq!(
                pssm_extend_one_hit(&pssm, &subject, s_off, q_off, dropoff, word_size),
                one_hit,
                "a query's PSSM, one hit, {case}"
            );
        }
        above += u32::from(expected.ungapped_data.score == i32::MAX);
        let diagonal: i64 = (0..)
            .map(|i| (q_off + i, s_off + i))
            .take_while(|&(q, s)| (q as usize) < rows_count && (s as usize) < subject.len())
            .map(|(q, s)| i64::from(pssm.rows[q as usize][usize::from(subject[s as usize])]))
            .sum();
        wrapped += u32::from(i32::try_from(diagonal).is_err());
    }
    // The draws reach what the test is for.
    assert!(above > 1_000 && wrapped > 1_000, "{above} {wrapped}");
}

// The two ways in which 32-bit sums lose a hit or its place without a word: a small sum above 0
// plus a score near `INT4_MAX` (which wraps to below 0 and ends the walk), and a score near
// `INT4_MIN` below the best (whose fall wraps, so the walk goes on past it).
#[test]
fn a_sum_past_32_bits_neither_ends_a_walk_nor_carries_it_on() {
    let mut pssm = rows(8);
    let subject = [1u8; 8];
    pssm.rows[6][1] = i32::MAX - 2;
    let hit = pssm_extend_two_hit(&AnyRows(&pssm), &subject, 3, 3, 3, 16, 3);
    assert_eq!(
        (hit.ungapped_data.q_start, hit.ungapped_data.length),
        (0, 8)
    );
    assert_eq!(hit.ungapped_data.score, i32::MAX);
    pssm.rows[6][1] = 5;
    pssm.rows[1][1] = i32::MIN;
    let hit = pssm_extend_two_hit(&AnyRows(&pssm), &subject, 3, 3, 3, i32::MAX, 3);
    assert_eq!(
        (hit.ungapped_data.q_start, hit.ungapped_data.length),
        (2, 6)
    );
    assert_eq!(hit.ungapped_data.score, 30);
}

// A PSSM that scores letter 1 (A) +5 and every other letter -4 at every position: the
// extensions then behave as on a sequence of A against BLOSUM62-like scores.
fn rows(len: usize) -> QueryPssm {
    let mut row = [-4i32; BLASTAA_SIZE];
    row[1] = 5;
    QueryPssm::new(vec![row; len])
}

// Hand-checked against `s_BlastAaExtendTwoHit` (aa_ungapped.c:1104-1157): the subject has
// A at 2..=9 and W elsewhere; hits at s 3 and s 6 on the diagonal q = s.
#[test]
fn two_hit_extends_both_ways_to_the_run_of_matches() {
    let pssm = rows(12);
    let mut subject = [20u8; 12];
    subject[2..10].fill(1);
    // s_left_off = last_hit + word_size = 3 + 3; the second hit at s 6, q 6.
    let hit = pssm_extend_two_hit(&pssm, &subject, 6, 6, 6, 16, 3);
    assert!(hit.right_extend);
    // The run of eight A from 2 to 9 scores 40.
    assert_eq!(
        hit.ungapped_data,
        BlastpUngappedData {
            q_start: 2,
            s_start: 2,
            length: 8,
            score: 40,
        }
    );
    // The right walk from s 9 reaches 40 at s 9 and drops by 4 at s 10 and 11 (8 < 16): it
    // ends at the subject's end, s_last_off 9 + 3 = 12.
    assert_eq!(hit.s_last_off, 12);
}

// The left extension that does not reach the first hit leaves the right side alone.
#[test]
fn two_hit_without_reaching_the_first_hit_does_not_extend_right() {
    let pssm = rows(20);
    let mut subject = [20u8; 20];
    subject[10..13].fill(1);
    // First hit far to the left (s_left_off 3): the walk left from s 9 drops after the
    // word.
    let hit = pssm_extend_two_hit(&pssm, &subject, 3, 10, 10, 7, 3);
    assert!(!hit.right_extend);
    assert_eq!(hit.ungapped_data.q_start, 10);
    assert_eq!(hit.ungapped_data.length, 3);
    assert_eq!(hit.ungapped_data.score, 15);
    assert_eq!(hit.s_last_off, 13);
}

#[test]
fn one_hit_extends_from_the_best_part_of_the_word() {
    let pssm = rows(10);
    let mut subject = [20u8; 10];
    subject[3..7].fill(1);
    // Word at q 2 / s 2: W A A -> sum -4 (reset), 5, 10.
    let hit = pssm_extend_one_hit(&pssm, &subject, 2, 2, 16, 3);
    assert_eq!(
        hit.ungapped_data,
        BlastpUngappedData {
            q_start: 3,
            s_start: 3,
            length: 4,
            score: 20,
        }
    );
}
