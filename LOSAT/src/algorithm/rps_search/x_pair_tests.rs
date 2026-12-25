use std::sync::atomic::{AtomicBool, Ordering};

use super::super::wordfinder::RpsDiag;
use super::super::{RpsPastRows, RpsRows, RpsRowsWhole};
use super::*;
use crate::algorithm::pssm_search::ungapped::pssm_extend_two_hit;
use crate::core::blast_util::BLASTAA_SIZE;

/// A small LCG (Numerical Recipes), enough to vary the draws.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as u32
    }

    /// A value in `lo..=hi`.
    fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + (self.next() % (hi - lo + 1) as u32) as i32
    }

    /// A PSSM cell: mostly small, some NCBI sentinels (-32767) and some large scores, so a walk
    /// stops at every place; at most 64 rows and letters, so no sum overflows.
    fn cell(&mut self) -> i32 {
        match self.next() % 32 {
            0 | 1 => -32767,
            2 => self.range(100, 1000),
            _ => self.range(-6, 6),
        }
    }
}

fn past_rows<'a>(row: &'a [Option<i32>; BLASTAA_SIZE], concat_length: i32) -> RpsPastRows<'a> {
    RpsPastRows {
        row,
        concat_length,
        overran: AtomicBool::new(false),
    }
}

/// `extend_pair` against `pssm_extend_two_hit` (word of three letters), the path of
/// `LOSAT_X_RPSPAIR=0`, on random rows, subjects, offsets, first hits and drop-offs, for the
/// rows of a whole file (`RpsRowsWhole`), of an alias `Lc` below the rows (`RpsRows`) and of an
/// alias `Lc` above them (NCBI's step past the rows, `RpsPastRows`, whose flag both must set
/// alike).
#[test]
fn extend_pair_matches_the_general_two_hit_extension() {
    let mut draws = Draws(0x5eed_c11d_0000_0001);
    let dropoffs = [-1, 0, 1, 2, 3, 5, 7, 11, 16, 30, 1_000, i32::MAX / 4];
    let mut turns = [0usize; 4];
    for _ in 0..100_000 {
        let rows_count = draws.range(3, 64) as usize;
        let rows: Vec<[i32; BLASTAA_SIZE]> = (0..rows_count)
            .map(|_| std::array::from_fn(|_| draws.cell()))
            .collect();
        let subject: Vec<u8> = (0..draws.range(3, 64))
            .map(|_| draws.next() as u8 % BLASTAA_SIZE as u8)
            .collect();
        let s_off = draws.range(0, subject.len() as i32 - 3);
        let q_off = draws.range(0, rows_count as i32 - 3);
        let first_end = draws.range(-4, s_off + 4);
        let dropoff = dropoffs[draws.next() as usize % dropoffs.len()];
        let past: [Option<i32>; BLASTAA_SIZE] =
            std::array::from_fn(|_| (!draws.next().is_multiple_of(3)).then(|| draws.cell()));
        let concat_length = rows_count as i32 + draws.range(0, 5);
        let case = format!(
            "rows={rows_count} s={s_off} q={q_off} first_end={first_end} x={dropoff} \
             subject={subject:?}"
        );

        let whole = RpsRowsWhole { rows: &rows };
        let expected = pssm_extend_two_hit(&whole, &subject, first_end, s_off, q_off, dropoff, 3);
        let actual = extend_pair(&whole, &subject, first_end, s_off, q_off, dropoff);
        assert_eq!(actual, expected, "whole {case}");
        let [a, b, c] = std::array::from_fn(|i| {
            rows[q_off as usize + i][usize::from(subject[s_off as usize + i])]
        });
        let sums = [0, a, a + b, a + b + c];
        let turn = (1..4).fold(0, |best, i| if sums[i] > sums[best] { i } else { best });
        turns[turn] += 1;

        let short = RpsRows {
            rows: &rows,
            length: draws.range(0, rows_count as i32) as usize,
            past: None,
        };
        assert_eq!(
            extend_pair(&short, &subject, first_end, s_off, q_off, dropoff),
            pssm_extend_two_hit(&short, &subject, first_end, s_off, q_off, dropoff, 3),
            "Lc={} {case}",
            short.length
        );

        let (expected_past, actual_past) = (
            past_rows(&past, concat_length),
            past_rows(&past, concat_length),
        );
        let (expected_rows, actual_rows) = (
            RpsRows {
                rows: &rows,
                length: rows_count,
                past: Some(&expected_past),
            },
            RpsRows {
                rows: &rows,
                length: rows_count,
                past: Some(&actual_past),
            },
        );
        assert_eq!(
            extend_pair(&actual_rows, &subject, first_end, s_off, q_off, dropoff),
            pssm_extend_two_hit(
                &expected_rows,
                &subject,
                first_end,
                s_off,
                q_off,
                dropoff,
                3
            ),
            "past Lc={concat_length} {case}"
        );
        assert_eq!(
            actual_past.overran.load(Ordering::Relaxed),
            expected_past.overran.load(Ordering::Relaxed),
            "overran Lc={concat_length} {case}"
        );
    }
    // The draws turn at every place of the word.
    assert!(turns.iter().all(|&n| n > 0), "{turns:?}");
}

/// The turning point on ties of the word's sums (the reference keeps the first strict maximum),
/// at every offset of a short query and subject, so the walk to the left has no letter, an odd
/// count or an even count of them before the word, with `s < q`, `s == q` and `s > q`.
#[test]
fn extend_pair_keeps_the_first_strict_maximum_of_the_word() {
    // (a, b, c): the word's scores; the comment gives the reference's turning point.
    let words = [
        (0, 0, 0),  // 0
        (-1, 1, 0), // 0: a + b = 0 is not above 0
        (2, 0, 0),  // 1
        (2, -2, 3), // 3
        (2, -1, 1), // 1: a + b + c = 2 ties a
        (1, 1, 0),  // 2: a + b + c ties a + b
        (1, 1, 1),  // 3
        (-3, 2, 2), // 3: a + b + c = 1 is the first sum above 0
        (5, -6, 2), // 1
    ];
    for &(a, b, c) in &words {
        for (s_len, rows_count) in [(3usize, 3usize), (4, 7), (7, 4), (9, 9), (12, 10)] {
            let mut rows = vec![[-1i32; BLASTAA_SIZE]; rows_count];
            for (pos, row) in rows.iter_mut().enumerate() {
                row[4] = (pos as i32 % 3) - 1;
            }
            for s_off in 0..=(s_len - 3) as i32 {
                for q_off in 0..=(rows_count - 3) as i32 {
                    let mut subject = vec![4u8; s_len];
                    for (i, score) in [a, b, c].into_iter().enumerate() {
                        let letter = 10 + i as u8;
                        subject[s_off as usize + i] = letter;
                        rows[q_off as usize + i][usize::from(letter)] = score;
                    }
                    let whole = RpsRowsWhole { rows: &rows };
                    for dropoff in [1, 2, 7] {
                        for first_end in [s_off - 3, s_off, s_off + 3] {
                            assert_eq!(
                                extend_pair(&whole, &subject, first_end, s_off, q_off, dropoff),
                                pssm_extend_two_hit(
                                    &whole, &subject, first_end, s_off, q_off, dropoff, 3
                                ),
                                "word=({a},{b},{c}) s={s_off} q={q_off} x={dropoff} \
                                 first_end={first_end}"
                            );
                        }
                    }
                    for i in 0..3 {
                        rows[q_off as usize + i][usize::from(10 + i as u8)] = -1;
                    }
                }
            }
        }
    }
}

/// `take_pair` against the reference's two branches as `two_hit_block` wrote them (the path of
/// `LOSAT_X_RPSPAIR=0`), for both states of the entry, at the window's and the word's edges and
/// at the 31-bit field's ends, the entry visited again and again; then on 2^20 random entries,
/// hits and windows, `here - last_hit` wrapping around in both directions.
#[test]
fn take_pair_matches_both_diagonal_states_and_window_edges() {
    fn previous(entry: &mut u32, here: i32, window: i32) -> Option<i32> {
        if entry.flag() {
            if here >= entry.last_hit() {
                entry.set(here, false);
            }
        } else {
            let diff = here.wrapping_sub(entry.last_hit());
            if diff >= window {
                entry.set(here, false);
            } else if diff >= RPS_WORDSIZE as i32 {
                return Some(entry.last_hit());
            }
        }
        None
    }
    let mut draws = Draws(0xa9c5_00ac);
    for window in [1, 2, 3, 4, 40, 127, i32::MAX] {
        for flagged in [false, true] {
            for start in [-(1 << 30), -40, 0, 17, (1 << 30) - 1] {
                let mut expected = 0u32;
                expected.set(start, flagged);
                let mut actual = expected;
                for trial in 0..4096 {
                    let state = draws.next();
                    let last = expected.last_hit();
                    let here = match trial % 9 {
                        0 => last.wrapping_add(window - 1),
                        1 => last.wrapping_add(window),
                        2 => last.wrapping_add(2),
                        3 => last.wrapping_add(3),
                        4 => last,
                        5 => last - 1,
                        6 => i32::MIN,
                        7 => i32::MAX,
                        _ => state as i32,
                    };
                    let pair = previous(&mut expected, here, window);
                    assert_eq!(take_pair(&mut actual, here, window), pair);
                    assert_eq!(actual, expected);
                    if pair.is_some() {
                        // Either write-back of the extension.
                        expected.set(state as i32, state & 0x200 != 0);
                        actual = expected;
                    }
                }
            }
        }
    }
    // Random draws of (last hit, here, window, flag): any `last_hit` of the 31-bit field, any
    // `here` of `i32`, windows from 1 to `i32::MAX`, either flag, so that `here - last_hit`
    // wraps around both ends of `i32`; the entry's bits after the step are the same.
    let mut wrapped = [0u32; 2];
    for trial in 0..1 << 20 {
        let last = ((draws.next() << 1) as i32) >> 1;
        let flagged = draws.next() & 1 != 0;
        let window = match trial % 5 {
            0 => i32::MAX,
            1 => draws.range(1, 4),
            2 => draws.next().max(1) as i32,
            _ => draws.range(1, 1 << 16),
        };
        let here = match trial % 7 {
            0 => last.wrapping_add(window),
            1 => last.wrapping_add(window - 1),
            2 => last.wrapping_add(draws.range(-4, 4)),
            3 => i32::MIN.wrapping_add(draws.range(0, 1 << 10)),
            4 => i32::MAX.wrapping_sub(draws.range(0, 1 << 10)),
            _ => ((draws.next() << 1) ^ draws.next()) as i32,
        };
        if here.checked_sub(last).is_none() {
            wrapped[usize::from(last < 0)] += 1;
        }
        let mut expected = 0u32;
        expected.set(last, flagged);
        let mut actual = expected;
        let pair = previous(&mut expected, here, window);
        assert_eq!(
            take_pair(&mut actual, here, window),
            pair,
            "last {last} here {here} window {window} flagged {flagged}"
        );
        assert_eq!(
            actual, expected,
            "last {last} here {here} window {window} flagged {flagged}"
        );
    }
    // Both ways round: `here` far above a negative last hit and far below a positive one.
    assert!(
        wrapped.iter().all(|&n| n > 0),
        "wrap-around draws {wrapped:?}"
    );
}
