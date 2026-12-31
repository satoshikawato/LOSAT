use super::super::{BlastpUngappedData, InitHSP};
use super::ChainScores;

/// NCBI's loop over the nodes as written: a pair whose sum beats the node's best replaces it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3580-3626
fn best_scores_by_pairs(hsps: &[InitHSP], word_cutoff: i32, gap_open: i32) -> Vec<i32> {
    let mut best: Vec<i32> = hsps.iter().map(|hsp| hsp.ungapped_data.score).collect();
    for k in (0..hsps.len()).rev() {
        let self_score = best[k];
        for j in k + 1..hsps.len() {
            let (left, right) = (&hsps[k].ungapped_data, &hsps[j].ungapped_data);
            let q_diff = right.q_start - left.q_start + left.length;
            let s_diff = right.s_start - left.s_start + left.length;
            if s_diff < 0 {
                continue;
            }
            let mut new_score = self_score + best[j];
            new_score += (q_diff.min(s_diff) * 3).min(word_cutoff);
            new_score -= (q_diff - s_diff).abs().max(1);
            new_score -= gap_open;
            if new_score > best[k] {
                best[k] = new_score;
            }
        }
    }
    best
}

fn next(state: &mut u64, below: i32) -> i32 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    (*state % below as u64) as i32
}

// Lists of 0 to 40 alignments (every remainder of a register of eight, one to five registers) and
// one of 700, near each other and far apart, before and after each other on the subject; the same
// columns are used again for a shorter list. Both the build the CPU takes and the plain one.
#[test]
fn best_scores_are_those_of_the_pair_loop() {
    let mut state = 0x9e37_79b9_7f4a_7c15;
    let mut columns = ChainScores::default();
    let (mut linked, mut before) = (0, 0);
    for round in 0..600 {
        let count = if round == 300 {
            700
        } else {
            next(&mut state, 41)
        };
        let span = [60, 400, 35_000][round % 3];
        let mut hsps: Vec<InitHSP> = (0..count)
            .map(|_| InitHSP {
                q_seed_absolute: 0,
                s_seed: 0,
                ungapped_data: BlastpUngappedData {
                    q_start: next(&mut state, span),
                    s_start: next(&mut state, span),
                    length: 3 + next(&mut state, 60),
                    score: 11 + next(&mut state, 90),
                },
            })
            .collect();
        hsps.sort_by_key(|hsp| hsp.ungapped_data.q_start);
        let word_cutoff = 10 + next(&mut state, 40);
        let gap_open = 5 + next(&mut state, 10);
        let wanted = best_scores_by_pairs(&hsps, word_cutoff, gap_open);
        assert_eq!(columns.best_scores(&hsps, word_cutoff, gap_open), wanted);

        if hsps.len() > 1 {
            columns.best.clear();
            columns
                .best
                .extend(hsps.iter().map(|hsp| hsp.ungapped_data.score));
            columns.link(&hsps, word_cutoff, gap_open);
            assert_eq!(columns.best, wanted);
        }

        linked += (hsps.iter().zip(&wanted))
            .filter(|(hsp, &best)| best > hsp.ungapped_data.score)
            .count();
        before += (hsps.windows(2))
            .filter(|pair| {
                let (left, right) = (&pair[0].ungapped_data, &pair[1].ungapped_data);
                right.s_start - left.s_start + left.length < 0
            })
            .count();
    }
    assert!(linked > 1000 && before > 1000, "{linked} {before}");
}
