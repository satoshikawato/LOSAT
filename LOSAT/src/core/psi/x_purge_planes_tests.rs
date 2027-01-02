use crate::core::psi::stages::{purge_biased_segments, PackedMsa, GAP, X};
use crate::core::psi::{PsiMsa, PsiMsaCell};
use crate::utils::random_tests::Random;

/// Rows over a query of `length` letters as psiblast and `-in_msa` make them: aligned stretches
/// that copy the query or an earlier row with some letters changed, gaps and X among them, and
/// cells that are not aligned, some of which hold a letter (as `-in_msa`'s first row does in lower
/// case; here every row, which asks more).
fn random_rows(random: &mut Random, length: usize, rows: usize) -> PsiMsa {
    let letters = [1u8, 3, 4, 5, 6, 11, 17, 20, GAP, X];
    let mut msa = PsiMsa::new(length, rows);
    for cell in &mut msa.rows[0] {
        cell.letter = random.pick(&letters[..8]);
        if random.below(12) == 0 {
            cell.letter = X;
        }
        cell.is_aligned = random.below(40) != 0;
    }
    for row in 1..=rows {
        let mut position = random.below(length / 3 + 1);
        while position < length {
            let stop = (position + 1 + random.below(length)).min(length);
            let source = msa.rows[random.below(row)].clone();
            let changes = random.pick(&[3u32, 12, 40, 1000]);
            for (cell, from) in msa.rows[row][position..stop]
                .iter_mut()
                .zip(&source[position..stop])
            {
                *cell = PsiMsaCell {
                    letter: if random.below(changes) == 0 {
                        random.pick(&letters)
                    } else {
                        from.letter
                    },
                    is_aligned: true,
                };
            }
            position = stop + 1 + random.below(length / 2 + 1);
        }
        for cell in &mut msa.rows[row] {
            if !cell.is_aligned && random.below(6) == 0 {
                cell.letter = random.pick(&letters);
            }
        }
    }
    msa
}

// The planes and NCBI's walk purge the same cells and leave out the same rows: lengths on both
// sides of a block's 64 positions, and rows alike enough that many pairs purge.
#[test]
fn planes_purge_what_the_walk_purges() {
    let mut random = Random::splitmix(20270102);
    let (mut ranges, mut whole_rows) = (0, 0);
    for case in 0..3000 {
        let length = match case % 4 {
            0 => random.pick(&[1usize, 2, 63, 64, 65, 127, 128, 129, 192]),
            1 => 1 + random.below(20usize),
            _ => 1 + random.below(300usize),
        };
        let rows = 1 + random.below(9usize);
        let msa = random_rows(&mut random, length, rows);
        let mut walked = PackedMsa::new(msa.clone());
        let mut planes = PackedMsa::new(msa.clone());
        purge_biased_segments(&mut walked, false);
        purge_biased_segments(&mut planes, true);
        assert_eq!(walked.data, planes.data, "case {case}: {msa:?}");
        assert_eq!(
            walked.use_sequence, planes.use_sequence,
            "case {case}: {msa:?}"
        );
        for (row, used) in walked.use_sequence.iter().enumerate() {
            whole_rows += usize::from(!used);
            ranges += usize::from(*used && walked.data[row] != msa.rows[row]);
        }
    }
    assert!(ranges > 300 && whole_rows > 300, "{ranges} {whole_rows}");
}

/// An alignment of `rows`: `.` is a cell that is not aligned, a letter an aligned one.
fn rows_of(rows: &[&str]) -> PsiMsa {
    let mut msa = PsiMsa::new(rows[0].len(), rows.len() - 1);
    for (cells, row) in msa.rows.iter_mut().zip(rows) {
        for (cell, letter) in cells.iter_mut().zip(row.bytes()) {
            if letter != b'.' {
                cell.letter = crate::utils::matrix::aa_char_to_ncbistdaa(letter);
                cell.is_aligned = true;
            }
        }
    }
    msa
}

// Two inputs that random rows seldom make. The pairs come by their distance: taken row by row, the
// fourth row would stay. And a purged X is no X for the pairs that follow: else the last row's
// identities, 40 of 43 positions, would count as 40 of 42 and reach the limit of 0.94.
#[test]
fn pairs_come_by_distance_and_a_purged_x_is_gone() {
    let e = |n: usize| "E".repeat(n);
    let second = format!("DX.{}", e(40));
    for (rows, used) in [
        (
            vec!["AA", "D.", ".A", "DX", "DA"],
            vec![true, true, false, false, false],
        ),
        (
            vec![
                &*"A".repeat(43),
                &*format!("DX{}", ".".repeat(41)),
                &second,
                &e(43),
            ],
            vec![true, true, true, true],
        ),
    ] {
        for x_rows in [false, true] {
            let mut packed = PackedMsa::new(rows_of(&rows));
            purge_biased_segments(&mut packed, x_rows);
            assert_eq!(packed.use_sequence, used, "{rows:?} {x_rows}");
        }
    }
}

#[test]
fn an_empty_query_has_nothing_to_purge() {
    let mut packed = PackedMsa::new(PsiMsa::new(0, 2));
    purge_biased_segments(&mut packed, true);
    assert_eq!(packed.use_sequence, [true; 3]);
}
