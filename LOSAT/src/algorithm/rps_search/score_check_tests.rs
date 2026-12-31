use super::*;

const MAX: i32 = i32::MAX;

/// Two profiles of 2 and 1 rows, each with its sentinel row, every cell -1 but those given as
/// (row, letter, score).
fn volume(cells: &[(usize, usize, i32)]) -> (Vec<[i32; BLASTAA_SIZE]>, [i32; 3]) {
    let mut rows = vec![[-1i32; BLASTAA_SIZE]; 5];
    rows[2] = [-32767; BLASTAA_SIZE];
    rows[4] = [-32767; BLASTAA_SIZE];
    for &(row, letter, score) in cells {
        rows[row][letter] = score;
    }
    (rows, [0, 3, 5])
}

fn check(checked: Option<&CheckedMarks>, alphabet: usize) -> ScoreCheck<'_> {
    ScoreCheck {
        checked,
        alphabet,
        program: "RPSBLAST",
    }
}

fn sum_refusal(profile: usize, bound: i64) -> String {
    format!(
        "a profile database whose profile {profile} can score {bound} (above 2147483647, where NCBI BLAST+'s 32-bit scores overflow) is not supported by LOSAT's RPSBLAST"
    )
}

#[test]
fn a_profile_is_refused_from_the_first_sum_above_32_bits_of_its_own_rows() {
    // The best scores above 0 of the rows, the sentinel row's too; a row without one adds 0.
    for (cells, bound) in [
        (vec![(0, 3, MAX)], None),
        (vec![(0, 3, MAX), (0, 7, MAX)], None),
        (vec![(0, 3, MAX - 1), (1, 9, 1)], None),
        (vec![(0, 3, MAX), (1, 9, 1)], Some(i64::from(MAX) + 1)),
        (vec![(0, 3, MAX), (1, 9, MAX)], Some(2 * i64::from(MAX))),
        (vec![(0, 3, MAX), (2, 9, 1)], Some(i64::from(MAX) + 1)),
        // The next profile's.
        (vec![(3, 3, MAX), (4, 3, MAX)], None),
    ] {
        let (rows, offsets) = volume(&cells);
        let first = check(None, 28).profile(0, &rows, &offsets);
        match bound {
            None => first.unwrap(),
            Some(bound) => assert_eq!(first.unwrap_err().to_string(), sum_refusal(0, bound)),
        }
    }
    let (rows, offsets) = volume(&[(3, 3, MAX), (4, 3, MAX)]);
    let second = check(None, 28).profile(1, &rows, &offsets).unwrap_err();
    assert_eq!(second.to_string(), sum_refusal(1, 2 * i64::from(MAX)));
}

#[test]
fn a_score_whose_window_sum_can_leave_32_bits_is_refused() {
    assert!(i64::from(LOWEST_SCORE) * 11 >= i64::from(i32::MIN));
    assert!(i64::from(LOWEST_SCORE - 1) * 11 < i64::from(i32::MIN));
    let (rows, offsets) = volume(&[(1, 5, LOWEST_SCORE)]);
    check(None, 28).profile(0, &rows, &offsets).unwrap();
    for score in [LOWEST_SCORE - 1, i32::MIN] {
        let (rows, offsets) = volume(&[(1, 5, score)]);
        check(None, 28).profile(1, &rows, &offsets).unwrap();
        assert_eq!(
            check(None, 28)
                .profile(0, &rows, &offsets)
                .unwrap_err()
                .to_string(),
            format!(
                "a profile database with a score of {score} (below -195225786, where NCBI BLAST+'s 32-bit scores can overflow) is not supported by LOSAT's RPSBLAST"
            )
        );
    }
}

/// The sums and the limit against the plain reading of every score, with the score that decides at
/// each place of the rows, for both alphabets of the format.
#[test]
fn the_score_bounds_are_those_of_every_single_score() {
    for alphabet in [26usize, 28] {
        let rows_of = |cells: &[i32]| -> Vec<[i32; BLASTAA_SIZE]> {
            let row = |scores: &[i32]| {
                let mut row = [0; BLASTAA_SIZE];
                row[..alphabet].copy_from_slice(scores);
                row
            };
            cells.chunks_exact(alphabet).map(row).collect()
        };
        let mut cells: Vec<i32> = (0..3 * alphabet as i32)
            .map(|cell| cell % 7 * 300 - 900)
            .collect();
        cells[5] = -32768;
        assert_eq!(score_bounds(&rows_of(&cells), alphabet), (3 * 900, -32768));
        for place in 0..cells.len() {
            let kept = cells[place];
            for score in [
                i32::MIN,
                LOWEST_SCORE - 1,
                LOWEST_SCORE,
                LOWEST_SCORE + 1,
                i32::MAX,
            ] {
                cells[place] = score;
                let best = |row: &[i32]| i64::from(row.iter().copied().max().unwrap().max(0));
                let sum: i64 = cells.chunks_exact(alphabet).map(best).sum();
                let lowest = cells.iter().copied().min().unwrap();
                let rows = rows_of(&cells);
                assert_eq!(
                    score_bounds(&rows, alphabet),
                    (sum, lowest),
                    "{place} {score}"
                );
                // The limit itself is searched.
                let refused = score < LOWEST_SCORE || sum > i64::from(MAX);
                assert_eq!(
                    check(None, alphabet).rows(0, &rows).is_err(),
                    refused,
                    "{place} {score}"
                );
            }
            cells[place] = kept;
        }
        let below_0 = rows_of(&vec![-1; alphabet]);
        assert_eq!(score_bounds(&below_0, alphabet), (0, -1));
        // Of two such scores the lower one, not the first.
        (cells[3], cells[40]) = (LOWEST_SCORE - 1, LOWEST_SCORE - 2);
        let error = check(None, alphabet).rows(0, &rows_of(&cells)).unwrap_err();
        let lower = format!("with a score of {} (below", LOWEST_SCORE - 2);
        assert!(error.to_string().contains(&lower), "{error}");
    }
}

#[test]
fn the_columns_past_a_26_column_file_are_not_read() {
    for score in [MAX, i32::MIN] {
        let (rows, offsets) = volume(&[(0, 25, 1), (0, 26, score), (1, 27, score)]);
        check(None, 26).profile(0, &rows, &offsets).unwrap();
        check(None, 28).profile(0, &rows, &offsets).unwrap_err();
    }
}

#[test]
fn a_profile_that_passed_is_read_once_and_a_refused_one_each_time() {
    let checked = CheckedMarks::new(2);
    let (good, offsets) = volume(&[]);
    let (bad, _) = volume(&[(0, 0, MAX), (1, 0, MAX), (3, 0, MAX), (4, 0, MAX)]);
    let asked = check(Some(&checked), 28);
    asked.profile(1, &bad, &offsets).unwrap_err();
    asked.profile(1, &bad, &offsets).unwrap_err();
    asked.profile(1, &good, &offsets).unwrap();
    asked.profile(1, &bad, &offsets).unwrap();
    asked.profile(0, &bad, &offsets).unwrap_err();
}

#[test]
fn each_profile_has_a_bit_of_its_own() {
    for profiles in [0usize, 1, 63, 64, 65, 129] {
        let checked = CheckedMarks::new(profiles);
        for profile in (0..profiles).step_by(3) {
            checked.insert(profile);
        }
        for profile in 0..profiles {
            assert_eq!(checked.contains(profile), profile % 3 == 0, "{profile}");
        }
        // A profile past them (a file that grew since the check) is asked each time.
        checked.insert(profiles + 64);
        assert!(!checked.contains(profiles + 64));
    }
}
