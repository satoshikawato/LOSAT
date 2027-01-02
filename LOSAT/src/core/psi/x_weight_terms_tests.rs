use crate::core::psi::stages::{
    compute_alignment_blocks, compute_sequence_weights, AlignedBlock, Msa, PackedMsa,
    SequenceWeights, GAP, X,
};
use crate::core::psi::{PsiMsa, PsiMsaCell};
use crate::utils::random_tests::Random;

/// Rows over a query of `length` letters, each of one to three aligned stretches. They do not start
/// or end with a gap (`_PSIValidateMSA`), but for a first position in `leading_gaps`, whose block
/// then starts at -1. Some query cells are not aligned (`-in_msa`'s lower case), and `any_letter`
/// makes columns of more than 20 distinct letters.
fn random_rows(
    random: &mut Random,
    (length, rows): (usize, usize),
    any_letter: bool,
    leading_gaps: bool,
) -> PsiMsa {
    let mut msa = PsiMsa::new(length, rows);
    for cell in &mut msa.rows[0] {
        let x = random.below(25) == 0;
        *cell = PsiMsaCell {
            letter: if x { X } else { 1 + random.below(20u8) },
            is_aligned: random.below(15) != 0,
        };
    }
    let query = msa.rows[0].clone();
    for row in &mut msa.rows[1..] {
        let mut position = if length > 90 {
            random.below(4usize)
        } else if random.below(3) == 0 {
            0
        } else {
            random.below(length)
        };
        for _ in 0..1 + random.below(3) {
            let stop = if length > 90 {
                length - random.below(4usize)
            } else {
                (position + 1 + random.below(length)).min(length)
            };
            for p in position..stop {
                let inside = p > position && p + 1 < stop;
                let kind = if any_letter { 1 } else { random.below(10) };
                row[p] = PsiMsaCell {
                    letter: match kind {
                        _ if leading_gaps && p == 0 && random.below(2) == 0 => GAP,
                        0 if inside => GAP,
                        0..=3 => 1 + random.below(27u8),
                        _ => query[p].letter,
                    },
                    is_aligned: true,
                };
            }
            position = stop + 1 + random.below(length);
            if position >= length {
                break;
            }
        }
    }
    msa
}

/// The most distinct letters in a column of aligned cells.
fn most_distinct(msa: &Msa) -> usize {
    let letters = |p: usize| {
        msa.cell
            .iter()
            .filter(move |row| row[p].is_aligned)
            .map(move |row| row[p].letter)
    };
    let distinct = |p| {
        letters(p)
            .filter(|&l| l != GAP && l != X)
            .collect::<std::collections::BTreeSet<_>>()
            .len()
    };
    (0..msa.query_length).map(distinct).max().unwrap_or(0)
}

/// Every field that the stages after the weights read, floats by their bits.
fn fields(weights: &SequenceWeights) -> String {
    let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    format!(
        "{:?} {:?} {:?} {:?} {:?}",
        bits(&weights.sigma),
        weights
            .match_weights
            .iter()
            .map(|row| bits(row))
            .collect::<Vec<_>>(),
        bits(&weights.gapless_column_weights),
        weights.pos_distinct_distrib,
        weights.pos_num_participating,
    )
}

// The tables give the weights of NCBI's loops, bit for bit, with row numbers on both sides of the
// eight that are added side by side, in both modes of the engine.
#[test]
fn the_tables_give_the_weights_of_the_loops() {
    let mut random = Random::splitmix(4);
    let (mut before_start, mut most_letters) = (0, 0);
    for case in 0..1500 {
        let length = if case % 12 == 1 {
            91 + random.below(110usize)
        } else {
            1 + random.below(90usize)
        };
        let structure_group = case % 5 == 0;
        let any_letter = case % 7 == 0;
        let rows = 1 + random.below(if any_letter { 120usize } else { 40 });
        let input = random_rows(&mut random, (length, rows), any_letter, structure_group);
        let mut msa = Msa::new(PackedMsa::new(input.clone()));
        if structure_group {
            msa.structure_group_customization();
        }
        let mut blocks = AlignedBlock::new(length);
        compute_alignment_blocks(&msa, &mut blocks);
        before_start += blocks
            .pos_extnt
            .iter()
            .filter(|extent| extent.0 == -1 && extent.1 >= 0 && (extent.1 as usize) < length)
            .count();
        let [loops, tables] = [false, true].map(|x_rows| {
            let mut weights = SequenceWeights::new(msa.num_seqs, length);
            let result =
                compute_sequence_weights(&msa, &blocks, structure_group, x_rows, &mut weights);
            (result, fields(&weights))
        });
        assert_eq!(loops, tables, "case {case}: {input:?}");
        most_letters = most_letters.max(most_distinct(&msa));
    }
    assert!(
        before_start > 50 && most_letters > 20,
        "{before_start} {most_letters}"
    );
}

// The extents of the runs are those of `_PSIGetLeftExtents` and `_PSIGetRightExtents`, cell by
// cell, also where a row starts or ends with an aligned gap.
#[test]
fn the_runs_give_the_extents_of_the_cells() {
    let mut random = Random::splitmix(5);
    for case in 0..1500 {
        let length = 1 + random.below(40usize);
        let mut input = PsiMsa::new(length, 1 + random.below(5usize));
        for cell in input.rows.iter_mut().flatten() {
            cell.is_aligned = random.below(8) != 0;
            cell.letter = random.pick(&[GAP, 1, 2]);
        }
        let mut expected = vec![(-1, length as i32); length];
        for row in &input.rows[1..] {
            for p in (0..length).filter(|&p| row[p].is_aligned) {
                let first = (0..=p)
                    .rev()
                    .take_while(|&q| row[q].is_aligned)
                    .last()
                    .unwrap();
                let last = (p..length)
                    .take_while(|&q| row[q].is_aligned)
                    .last()
                    .unwrap();
                let left = if first == 0 && row[0].letter == GAP {
                    -1
                } else {
                    first as i32
                };
                let gap_end = last + 1 == length && row[last].letter == GAP;
                let right = if gap_end { length } else { last } as i32;
                expected[p] = (expected[p].0.max(left), expected[p].1.min(right));
            }
        }
        let mut blocks = AlignedBlock::new(length);
        compute_alignment_blocks(&Msa::new(PackedMsa::new(input.clone())), &mut blocks);
        assert_eq!(blocks.pos_extnt, expected, "case {case}: {input:?}");
    }
}
