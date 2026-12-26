// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158
use super::*;

// A toy matrix lets -X and C occur at exactly the last position of a gap.
fn fixture() -> XSentQuery {
    let mut keys = Box::new([(-128i64 << 32) - 1; 1024]);
    for (i, t) in [-128i64, -1, -2, -3, 4, 0, 5, 7].into_iter().enumerate() {
        keys[32 | i] = (t << 32) - 1;
    }
    XSentQuery {
        padded: super::super::padded_rows(&[1; 64]),
        keys: Box::leak(keys),
    }
}

#[test]
fn bfilter_equalities() {
    let query = fixture();
    let mut letters = [1; 24];
    letters[0] = 0;
    letters[23] = 0;
    letters[1..4].fill(4);
    letters[20..23].fill(4);
    let subject = XSentSubject::new(&letters).unwrap();
    for mode in [16, 32] {
        for x in [15, 16, 17] {
            for c in [11, 12, 13] {
                let mut diag = DiagStruct::clear(40);
                let skip = reject(
                    Config { mode, audit: true },
                    &query,
                    subject,
                    3,
                    19,
                    19,
                    x,
                    c,
                    &mut diag,
                    117,
                );
                assert_eq!(skip, x <= 16 && c > 12);
                assert_eq!(diag.last_hit(), if skip { 117 } else { -40 });
                assert_eq!(diag.flag(), 0);
            }
        }
        assert_eq!(probe(mode, &query, subject, -1, 19, 19, 16, 13), (false, 0));
        assert_eq!(probe(mode, &query, subject, 3, 19, 18, 16, 13), (false, 0));
        assert_eq!(probe(mode, &query, subject, 3, 3, 3, 16, 13), (false, 0));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-921,1089-1158
#[test]
fn bfilter_random_and_tied_prefixes() {
    let query = fixture();
    let mut state = 707u32;
    let mut skips = [0u64; 2];
    for gap in 0..=36 {
        let p = 3 + gap;
        for r in 0..512 {
            let mut letters = [0u8; 66];
            for t in &mut letters[1..65] {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                *t = [1, 1, 2, 2, 3, 3, 4, 5][(state >> 29) as usize];
            }
            letters[1..4].fill(4);
            if r % 2 == 0 {
                letters[p + 1..p + 4].copy_from_slice(&[7, 7, 5]);
            }
            let subject = XSentSubject::new(&letters).unwrap();
            let x = 1 + r % 24;
            let c = 12 + r % 25;
            // SAFETY: two sentinel buffers of length 66, scores -128..7, X in 1..24.
            let hit = unsafe { super::super::two_hit(&query, subject, 3, p, p, x) }.unwrap();
            let (_, best, right) = walk_steps(&query, subject, 3, p, p, x);
            assert_eq!((best, right), (hit.ungapped_data.score, hit.right_extend));
            let mut diag = DiagStruct::clear(40);
            // SAFETY: same toy matrix, bounds and checked X as above.
            let b3 = unsafe {
                arm(
                    Config {
                        mode: 3,
                        audit: true,
                    },
                    &query,
                    subject,
                    3,
                    p,
                    p,
                    x,
                    c,
                    &mut diag,
                    117,
                )
            };
            assert_eq!(b3.is_none(), probe(16, &query, subject, 3, p, p, x, c).0);
            if let Some(ref actual) = b3 {
                assert_eq!(signature(actual), signature(&hit));
            } else {
                assert_eq!(diag.last_hit(), 117);
            }
            for (idx, mode) in [16, 32].into_iter().enumerate() {
                if probe(mode, &query, subject, 3, p, p, x, c).0 {
                    assert!(!hit.right_extend && hit.ungapped_data.score < c);
                    skips[idx] += 1;
                }
            }
        }
    }
    assert!(skips[0] > 0 && skips[1] >= skips[0]);
}
