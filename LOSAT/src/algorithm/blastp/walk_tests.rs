// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
use super::super::{blosum62_keys, padded_rows, KeyTable};
use super::*;
use std::sync::OnceLock;

fn query(a: &[u8]) -> XSentQuery {
    static KEYS: OnceLock<Box<KeyTable>> = OnceLock::new();
    XSentQuery {
        padded: padded_rows(a),
        keys: KEYS.get_or_init(|| blosum62_keys().unwrap()).as_ref(),
    }
}

fn subject(b: &[u8]) -> Vec<u8> {
    let mut padded = vec![0];
    padded.extend_from_slice(b);
    padded.push(0);
    padded
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
// The explicit bound and a separate signed sum check both key and SIMD walks.
fn reference(q: &XSentQuery, s: XSentSubject<'_>, lane: Lane) -> Answer {
    let mut a = Answer::default();
    if lane.q == 0 || lane.s == 0 {
        return a;
    }
    let mut current = 0;
    for i in 0..=lane.q.min(lane.s) {
        let row = q.padded[(lane.q - i) as usize];
        let col = s.aa_seq[(lane.s - i) as usize];
        current += ((q.keys[row as usize | col as usize] + 1) >> 32) as i32;
        a.steps += 1;
        if current > a.score {
            a.score = current;
            a.len = a.steps;
        }
        if a.score - current >= lane.x {
            return a;
        }
    }
    panic!("walk passed a sentinel");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
fn check(q: &XSentQuery, buffer: &[u8], lanes: &[Lane]) {
    let s = XSentSubject::new(buffer).unwrap();
    for group in lanes.chunks(8) {
        let n = group.len();
        let mut input = [Lane {
            q: i32::MAX,
            s: 1,
            x: 1,
        }; 8];
        input[..n].copy_from_slice(group);
        let mut expected = [Answer::default(); 8];
        for i in 0..n {
            expected[i] = reference(q, s, input[i]);
        }
        // SAFETY: all active lanes refer to the checked buffers. The
        // out-of-range poison lanes must remain untouched.
        assert_eq!(unsafe { run::<false>(q, s, &input, n) }, expected);
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            // SAFETY: runtime test above and same inputs as the scalar check.
            assert_eq!(unsafe { run::<true>(q, s, &input, n) }, expected);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[test]
fn every_binary_pair_through_six() {
    for n in 1usize..=6 {
        for bits in 0..(1usize << (2 * n)) {
            let seq = |k: usize| -> Vec<u8> {
                (k..k + n)
                    .map(|i| if bits & (1 << i) == 0 { 1 } else { 20 })
                    .collect()
            };
            let q = query(&seq(0));
            let b = subject(&seq(n));
            let lanes = [1, 2, 3, 4, 5, 7, 13, 127].map(|x| Lane {
                q: n as i32,
                s: n as i32,
                x,
            });
            check(&q, &b, &lanes);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[test]
fn equal_best_equal_drop_and_recovery() {
    let q = query(&[1; 6]);
    // A/A +4, A/C 0, A/W -3, reading from the right.
    let b = subject(&[1, 1, 1, 20, 3, 1]);
    let s = XSentSubject::new(&b).unwrap();
    let lanes = [2, 3, 4, 127, 2, 3, 4, 127].map(|x| Lane { q: 6, s: 6, x });
    check(&q, &b, &lanes);
    assert_eq!(
        reference(&q, s, lanes[1]),
        Answer {
            score: 4,
            len: 1,
            steps: 3
        }
    );
    assert_eq!(
        reference(&q, s, lanes[2]),
        Answer {
            score: 13,
            len: 6,
            steps: 7
        }
    );
    let b = subject(&[1, 1, 1, 1, 1, 20]);
    check(&q, &b, &lanes);
    assert_eq!(
        reference(&q, XSentSubject::new(&b).unwrap(), lanes[2]).score,
        17
    );
    let stop = [Lane { q: 6, s: 6, x: 3 }; 8];
    check(&q, &b, &stop);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[test]
fn one_long_lane_and_batch_edges() {
    let size = 131_071;
    let q = query(&vec![20; size]);
    let b = subject(&vec![20; size]);
    let mut lanes = [Lane { q: 1, s: 1, x: 127 }; 17];
    lanes[4].q = size as i32;
    lanes[4].s = size as i32;
    lanes[5].q = 0;
    lanes[6].s = 0;
    lanes[9].q = size as i32;
    lanes[10].s = size as i32;
    for count in [1, 2, 3, 4, 5, 6, 7, 8, 9, 15, 16, 17] {
        check(&q, &b, &lanes[..count]);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[test]
fn random_turns_ambiguity_and_internal_sentinels() {
    let mut r = 0x92ae_5912_ee65_121au64;
    let mut draw = |limit: u64| {
        r ^= r << 13;
        r ^= r >> 7;
        r ^= r << 17;
        r % limit
    };
    for i in 0..2000 {
        let a = draw(512);
        let b = if i < 6 { i } else { draw(512) };
        let q = query(&(0..a).map(|_| draw(28) as u8).collect::<Vec<_>>());
        let s = subject(&(0..b).map(|_| draw(28) as u8).collect::<Vec<_>>());
        let lanes: Vec<_> = (0..1 + draw(17))
            .map(|_| Lane {
                q: draw(a + 1) as i32,
                s: draw(b + 1) as i32,
                x: 1 + draw(127) as i32,
            })
            .collect();
        check(&q, &s, &lanes);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:512-606
// Check ordered writes to the real ring at a cell boundary, including a
// wrap, overlap, suppression and the equality case of the save threshold.
#[test]
#[cfg(target_arch = "x86_64")]
fn ring_and_cutoff() {
    use super::super::{left, two_hit};
    use crate::algorithm::common::diag_entry::{x_test_hit, DiagStruct};
    if !std::is_x86_feature_detected!("avx2") {
        return;
    }
    let q = query(&[1; 200]);
    let mut letters = vec![1; 170];
    letters[56..70].fill(20);
    let pad = subject(&letters);
    let s = XSentSubject::new(&pad).unwrap();
    let offset = 40;
    let mask = 255;
    for mode in [1, 2, 3] {
        for delta in [-1, 0, 1] {
            let mut expected = [DiagStruct::default(); 256];
            let mut actual = expected;
            let mut stats = left::Audit::default();
            let mut saves = Vec::new();
            let mut exact = Vec::new();
            for b in [
                0i32, 2, 3, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56,
                57, 58, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 69, 70, 71, 72, 78, 79, 80, 81,
                119, 120, 121,
            ] {
                let mut hits = vec![];
                let mut cuts = [0; 200];
                for a in b.saturating_sub(5).max(0)..=b + 10 {
                    let coord = ((a - b) & mask) as usize;
                    let p = x_test_hit(&mut expected[coord], b, offset, 40, 3);
                    assert_eq!(p, x_test_hit(&mut actual[coord], b, offset, 40, 3));
                    if let Some((last, _)) = p {
                        hits.push(a);
                        let h =
                            unsafe { two_hit(&q, s, last + 3, b as usize, a as usize, 7) }.unwrap();
                        let cut = h.ungapped_data.score + delta;
                        cuts[a as usize] = cut;
                        if h.ungapped_data.score >= cut {
                            exact.push((a, b, h))
                        }
                        let d = &mut expected[coord];
                        d.set_flag(h.right_extend as u32);
                        d.set_last_hit(if h.right_extend {
                            h.s_last_off - 2 + offset
                        } else {
                            b + offset
                        });
                    }
                }
                left::cell::<true>(
                    left::Config { mode, audit: true },
                    &q,
                    s,
                    &hits,
                    b,
                    &mut actual,
                    mask,
                    offset,
                    &[0; 9],
                    &mut stats,
                    |a, _| Some((7, cuts[a as usize])),
                    |a, b, h| saves.push((a, b, *h)),
                );
                assert_eq!(actual, expected);
                assert_eq!(saves, exact);
            }
            assert!(stats.events > 0);
            assert_eq!(saves.is_empty(), delta > 0);
        }
    }
}
