//! Tests of `x_mb_flank.rs`.

use super::*;
use crate::algorithm::blastn::lookup::{x_mb_lookup_par::Words, MaskedInterval};

struct Rng(u64);
impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }
    fn dna(&mut self, len: usize) -> Vec<u8> {
        (0..len).map(|_| self.below(4) as u8).collect()
    }
}

fn pack(letters: &[u8]) -> Vec<u8> {
    letters
        .chunks(4)
        .map(|c| (0..4).fold(0, |b, i| b << 2 | c.get(i).copied().unwrap_or(0)))
        .collect()
}

fn words<'a>(
    queries: &'a [&'a [u8]],
    offsets: &'a [i32],
    masks: &'a [Vec<MaskedInterval>],
    word_length: usize,
    lut: usize,
) -> Words<'a> {
    Words {
        queries_blastna: queries,
        query_offsets: offsets,
        query_masks: masks,
        word_length,
        lut_word_length: lut,
        kmer_mask: (1 << (2 * lut)) - 1,
        ascending_cells: false,
    }
}

/// Every pair that matches over `word_length` letters around its lookup word (`s_BlastNaExtend`'s
/// rule, counted here letter by letter) passes the test, for queries with ambiguous letters and
/// masked ranges and matches at both ends of query and subject and of a scan range; and most words
/// beside other letters do not pass.
#[test]
fn no_pair_that_the_extension_keeps_is_dropped() {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    for (word_length, lut) in [
        (28, 12),
        (16, 12),
        (12, 10),
        (10, 9),
        (20, 11),
        (12, 11),
        (64, 12),
    ] {
        let mut queries: Vec<Vec<u8>> = Vec::new();
        for len in [word_length, 40 + word_length, 5_000, 90_000] {
            let mut q = rng.dna(len);
            for _ in 0..len / 700 {
                let at = rng.below(len);
                q[at] = 14;
            }
            queries.push(q);
        }
        let refs: Vec<&[u8]> = queries.iter().map(|q| q.as_slice()).collect();
        let masks: Vec<Vec<MaskedInterval>> = queries
            .iter()
            .map(|q| match q.len() {
                5_000.. => vec![MaskedInterval::new(1_000, 1_500)],
                _ => Vec::new(),
            })
            .collect();
        let positions = refs.iter().map(|q| q.len()).sum();
        let flanks = XFlanks::build(&words(&refs, &[0; 4], &masks, word_length, lut), positions)
            .expect("a word longer than the lookup word");
        let (mut kept, mut tested, mut random, mut passed) = (0, 0, 0, 0);
        for case in 0..4_000 {
            let q = refs[case % 4];
            // a piece of the query with a changed letter here and there, in random letters
            let len = (word_length + rng.below(60)).min(q.len());
            let from = match rng.below(4) {
                0 => 0,
                1 => q.len() - len,
                _ => rng.below(q.len() - len + 1),
            };
            let (before, after) = (rng.below(30), rng.below(50));
            let mut s = rng.dna(before);
            s.extend(q[from..from + len].iter().map(|&c| c & 3));
            s.extend(rng.dna(after));
            if rng.below(2) == 0 {
                let at = before + rng.below(len);
                s[at] = (s[at] + 1) & 3;
            }
            let packed = pack(&s);
            let s_range = s.len() - rng.below(3);
            for at in 0..=len - lut {
                let (q_at, s_at) = (from + at, before + at);
                if s_at + lut > s_range || q[q_at..q_at + lut] != s[s_at..s_at + lut] {
                    continue;
                }
                let masked = masks[case % 4]
                    .iter()
                    .any(|m| q_at < 1_500 && q_at + lut > m.start as usize);
                if masked {
                    continue;
                }
                let left = (1..=(word_length - lut).min(q_at).min(s_at))
                    .take_while(|&i| q[q_at - i] == s[s_at - i])
                    .count();
                let right = (0..word_length - lut - left)
                    .take_while(|&i| {
                        s_at + lut + i < s_range
                            && q.get(q_at + lut + i) == Some(&s[s_at + lut + i])
                    })
                    .count();
                if left + right < word_length - lut {
                    continue;
                }
                kept += 1;
                if let Some(look) = flanks.look(&packed, s_at) {
                    tested += 1;
                    assert!(flanks.has(look), "word {word_length} lut {lut} case {case}");
                }
            }
            let other = pack(&rng.dna(60));
            let look = flanks.look(&other, 20).expect("inside the subject");
            random += 1;
            passed += usize::from(flanks.has(look));
        }
        assert!(kept > 10_000 && tested > kept / 2, "{kept} {tested}");
        assert!(
            passed * 3 < random,
            "word {word_length}: {passed} of {random}"
        );
    }
}

/// The serial build and the pool's set the marks of a loop over every word start of the ranges,
/// each word's letters read on their own: also at the edges of the jobs that a query is split into,
/// of a masked range, of the query and beside an ambiguous letter.
#[test]
fn both_builds_set_the_marks_of_every_word() {
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut q = rng.dna(3 * JOB);
    for _ in 0..200 {
        let at = rng.below(q.len());
        q[at] = 14;
    }
    let short = rng.dna(300);
    let refs: [&[u8]; 2] = [&q, &short];
    let masks = vec![vec![MaskedInterval::new(1_000, 2_000)], Vec::new()];
    let offsets = [0, q.len() as i32 + 1];
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("a pool");
    for (word_length, lut) in [(28, 12), (10, 9), (64, 12)] {
        let words = words(&refs, &offsets, &masks, word_length, lut);
        let positions = q.len() + short.len();
        let half = (word_length - lut).div_ceil(2).min(MAX_HALF);
        let mut want = vec![0u64; positions * BITS_PER_POSITION / 64];
        let code = |letters: &[u8]| {
            letters
                .iter()
                .try_fold(0u64, |v, &c| (c < 4).then_some(v << 2 | u64::from(c)))
        };
        for (seq, masks) in refs.iter().zip(&masks) {
            for (start, end) in build_unmasked_ranges(seq.len(), masks) {
                for at in start..end + 1 - lut {
                    let Some(cell) = code(&seq[at..at + lut]) else {
                        continue;
                    };
                    let e = element(cell, want.len());
                    if let Some(k) = at.checked_sub(half).and_then(|a| code(&seq[a..at + lut])) {
                        want[e] |= side_bits(k, 0);
                    }
                    if let Some(k) = seq.get(at..at + lut + half).and_then(code) {
                        want[e] |= side_bits(k, 1);
                    }
                }
            }
        }
        let what = format!("word {word_length} lut {lut}");
        let serial = XFlanks::build(&words, positions).expect("flanks");
        assert!(serial.marks() == want, "{what}: the serial build");
        let on_pool = pool.install(|| XFlanks::build(&words, positions).expect("flanks"));
        assert!(on_pool.marks() == want, "{what}: the build on the pool");
    }
}

/// A word no longer than the lookup word has no neighbours to test.
#[test]
fn a_direct_word_has_no_table() {
    let q = Rng(7).dna(1_000);
    let refs: [&[u8]; 1] = [&q];
    assert!(XFlanks::build(&words(&refs, &[0], &[Vec::new()], 11, 11), 1_000).is_none());
}
