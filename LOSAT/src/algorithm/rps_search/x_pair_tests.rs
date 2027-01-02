use std::sync::atomic::{AtomicBool, Ordering};

use super::super::{RpsPastRows, RpsRows, RpsRowsWhole};
use super::*;
use crate::algorithm::pssm_search::ungapped::pssm_extend_two_hit;
use crate::algorithm::pssm_search::ungapped::tests::{exact, random_cell, DROPOFFS};
use crate::core::blast_util::BLASTAA_SIZE;
use crate::utils::random_tests::Random;

fn past_rows<'a>(row: &'a [Option<i32>; BLASTAA_SIZE], concat_length: i32) -> RpsPastRows<'a> {
    RpsPastRows {
        row,
        concat_length,
        overran: AtomicBool::new(false),
    }
}

/// `extend_pair` against NCBI's extension on exact sums (`exact::two_hit`) and against
/// `pssm_extend_two_hit` (word of three letters), the path of `LOSAT_X_RPSPAIR=0`, on random rows
/// (some with scores near the limits of `Int4`), subjects, offsets, first hits and drop-offs, for
/// the rows of a whole file (`RpsRowsWhole`), of an alias `Lc` below the rows (`RpsRows`) and of
/// an alias `Lc` above them (NCBI's step past the rows, `RpsPastRows`, whose flag both must set
/// alike; against the exact sums where the row after the rows has every letter and is the last).
#[test]
fn extend_pair_matches_the_general_two_hit_extension() {
    let mut random = Random::lcg(0x5eed_c11d_0000_0001);
    let mut turns = [0usize; 4];
    for round in 0..120_000 {
        let huge = [0, 3, 12, 40][round % 4];
        let rows_count = random.between(3, 64) as usize;
        let rows: Vec<[i32; BLASTAA_SIZE]> = (0..rows_count)
            .map(|_| std::array::from_fn(|_| random_cell(&mut random, huge)))
            .collect();
        let subject: Vec<u8> = (0..random.between(3, 64))
            .map(|_| random.next() as u8 % BLASTAA_SIZE as u8)
            .collect();
        let s_off = random.between(0, subject.len() as i32 - 3);
        let q_off = random.between(0, rows_count as i32 - 3);
        let first_end = random.between(-4, s_off + 4);
        let dropoff = DROPOFFS[random.next() as usize % DROPOFFS.len()];
        let past: [Option<i32>; BLASTAA_SIZE] = std::array::from_fn(|_| {
            (round % 3 == 0 || !random.next().is_multiple_of(3))
                .then(|| random_cell(&mut random, huge))
        });
        let concat_length = rows_count as i32 + random.between(0, 5);
        let case = format!(
            "rows={rows_count} s={s_off} q={q_off} first_end={first_end} x={dropoff} \
             subject={subject:?}"
        );

        let whole = RpsRowsWhole { rows: &rows };
        let expected = exact::two_hit(&rows, &subject, first_end, s_off, q_off, dropoff, 3);
        assert_eq!(
            pssm_extend_two_hit(&whole, &subject, first_end, s_off, q_off, dropoff, 3),
            expected,
            "general {case}"
        );
        let actual = extend_pair(&whole, &subject, first_end, s_off, q_off, dropoff);
        assert_eq!(actual, expected, "whole {case}");
        let [a, b, c] = std::array::from_fn(|i| {
            rows[q_off as usize + i][usize::from(subject[s_off as usize + i])]
        });
        let [a, b, c] = [a, b, c].map(i64::from);
        let sums = [0, a, a + b, a + b + c];
        let turn = (1..4).fold(0, |best, i| if sums[i] > sums[best] { i } else { best });
        turns[turn] += 1;

        let short = RpsRows {
            rows: &rows,
            length: random.between(0, rows_count as i32) as usize,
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
        if concat_length == rows_count as i32 + 1 && past.iter().all(Option::is_some) {
            let mut with_past = rows.clone();
            with_past.push(past.map(|score| score.unwrap()));
            let expected =
                exact::two_hit(&with_past, &subject, first_end, s_off, q_off, dropoff, 3);
            let actual = extend_pair(&actual_rows, &subject, first_end, s_off, q_off, dropoff);
            assert_eq!(actual, expected, "one row past {case}");
        }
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
