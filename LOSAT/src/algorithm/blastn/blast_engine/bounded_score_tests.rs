use super::*;
use crate::algorithm::blastn::alignment::{
    build_blastna_matrix, extend_gapped_heuristic_with_scratch, GapAlignScratch,
};

/// A small deterministic generator (xorshift64).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// A subject of `s_len` letters packed four a byte (first letter in the high bits), as the
/// preliminary stage reads it, and the query: a copy of a subject stretch around the seed with
/// substitutions, ambiguity codes and gaps at random distances, then random letters around it.
fn case(rng: &mut Rng) -> (Vec<u8>, Vec<u8>, usize, usize, usize) {
    let long = rng.below(5) == 0;
    let s_len = 1 + rng.below(if long { 400 } else { 90 });
    let subject: Vec<u8> = (0..s_len).map(|_| rng.below(4) as u8).collect();
    let mut packed = vec![0u8; s_len.div_ceil(4)];
    for (i, &b) in subject.iter().enumerate() {
        packed[i / 4] |= b << (2 * (3 - i % 4));
    }
    let ss = rng.below(s_len);
    let before = rng.below(ss + 1).min(150);
    let after = rng.below(s_len - ss + 1).min(150);
    let mut query: Vec<u8> = (0..rng.below(40)).map(|_| rng.below(4) as u8).collect();
    let qs = query.len() + before;
    let ambiguity = rng.below(4) == 0;
    for &b in &subject[ss - before..ss + after] {
        match rng.below(40) {
            0..=3 => query.push(rng.below(4) as u8),
            4 => {}
            5 => {
                query.push(b);
                query.push(rng.below(4) as u8);
            }
            6 if ambiguity => query.push(4 + rng.below(11) as u8),
            _ => query.push(b),
        }
    }
    query.extend((0..rng.below(40)).map(|_| rng.below(4) as u8));
    let qs = qs.min(query.len().saturating_sub(1));
    (query, packed, s_len, qs, ss)
}

/// The bound never rejects a hit whose two score-only alignments reach the cutoff: on random and
/// edge cases (seeds near either end, subjects whose last byte is partial, ambiguity codes, long
/// hits past the band's rows) and on many scores, gap costs and X-dropoffs, `below` is false at a
/// cutoff equal to the aligner's sum, which `below` at that cutoff would wrongly reject. It also
/// shows that the bound rejects most hits whose sum is well below the cutoff.
#[test]
fn bound_never_rejects_a_hit_that_reaches_the_cutoff() {
    let scores = [
        (1, -3),
        (1, -2),
        (1, -1),
        (1, -4),
        (2, -3),
        (2, -5),
        (2, -7),
        (3, -4),
        (4, -5),
        (5, -4),
    ];
    let gaps = [(5, 2), (2, 2), (0, 2), (3, 1), (1, 1), (6, 5), (10, 3)];
    let mut rng = Rng(0x1d2e_8073_abc5_bd99);
    let mut scratch = GapAlignScratch::new();
    let mut tried = 0usize;
    let mut rejected = 0usize;
    for round in 0..24_000usize {
        let (reward, penalty) = scores[round % scores.len()];
        let (gap_open, gap_extend) = gaps[(round / scores.len()) % gaps.len()];
        let matrix = build_blastna_matrix(reward, penalty);
        let x = match rng.below(4) {
            0 => 1 + rng.below(10) as i32,
            1 => 7 + rng.below(24) as i32,
            2 => 1 + rng.below(120) as i32,
            _ => 30,
        };
        let (query, packed, s_len, qs, ss) = case(&mut rng);
        let score = extend_gapped_heuristic_with_scratch(
            &query,
            &packed,
            s_len,
            qs,
            ss,
            1,
            reward,
            penalty,
            &matrix,
            gap_open,
            gap_extend,
            x,
            &mut scratch,
            true,
        )
        .4;
        let call = |cutoff| {
            below(
                &query, &packed, s_len, qs, ss, &matrix, gap_open, gap_extend, x, cutoff,
            )
        };
        assert!(
            !call(score),
            "rejected a hit that reaches the cutoff: score {score}, reward {reward}, penalty \
             {penalty}, gaps {gap_open}/{gap_extend}, X {x}, qs {qs}, ss {ss}, s_len {s_len}, \
             query {query:?}, packed {packed:?}"
        );
        for low in 1..=3 {
            assert!(!call(score - low));
        }
        if score >= 1 && (gap_open, gap_extend) == (5, 2) {
            tried += 1;
            if call(score + 2 * reward) {
                rejected += 1;
            }
        }
    }
    // With the default gap costs the bound is close to the aligner's sum: of the hits whose sum is
    // `2 * reward` below the cutoff, it rejects 2,346 of 3,096 (75.8 %) on this generator's cases;
    // the test asks for more than 70 % so that a looser bound shows here.
    assert!(rejected * 10 > tried * 7, "rejected {rejected} of {tried}");
}

/// Edge arguments: a seed past an end, a cutoff of 0, empty sides.
#[test]
fn bound_declines_edge_arguments() {
    let matrix = build_blastna_matrix(1, -3);
    let query = [0u8, 1, 2, 3, 0, 1, 2, 3];
    let packed = [0b0001_1011u8, 0b0001_1011];
    // Seeds past an end: the aligner returns 0 without aligning; the bound does not decide.
    assert!(!below(&query, &packed, 8, 8, 0, &matrix, 5, 2, 30, 50));
    assert!(!below(&query, &packed, 8, 0, 8, &matrix, 5, 2, 30, 50));
    // A cutoff of 0 or less is always reached.
    assert!(!below(&query, &packed, 8, 0, 0, &matrix, 5, 2, 30, 0));
    // A perfect 8-letter match scores 8: rejected at 9, not at 8.
    assert!(below(&query, &packed, 8, 0, 0, &matrix, 5, 2, 30, 9));
    assert!(!below(&query, &packed, 8, 0, 0, &matrix, 5, 2, 30, 8));
    // One-letter subject and query (the right side is empty).
    assert!(below(&[2], &[0b1000_0000], 1, 0, 0, &matrix, 5, 2, 30, 2));
    assert!(!below(&[2], &[0b1000_0000], 1, 0, 0, &matrix, 5, 2, 30, 1));
}
