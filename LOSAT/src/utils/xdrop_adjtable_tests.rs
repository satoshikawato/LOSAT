//! The opt-in adjusted-matrix table cache against the existing score source.
//! No NCBI counterpart: these tests check preparation and lifetime only. The DP
//! reference is the scalar port already used by xdrop_simd_tests.

use super::tests::{random_problem, reference, Rng};
use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:543-578,839-866
// No NCBI counterpart: every matrix value has the same 16-bit lookup representation,
// maximum and 8-bit plane; the four padding columns and rows remain zero.
fn assert_planes(cache: &mut Rows28TablesCache, scores: &[[i32; 28]; 28]) {
    let tables = cache.get(scores).expect("representable matrix");
    assert_eq!(tables.max, *scores.iter().flatten().max().unwrap());
    for (row, values) in scores.iter().enumerate() {
        for col in 0..32 {
            let value = values.get(col).copied().unwrap_or(0);
            let bits = value as i16 as u16;
            assert_eq!(tables.data[row * TAB + col], bits as u8);
            assert_eq!(tables.data[row * TAB + 32 + col], (bits >> 8) as u8);
            assert_eq!(
                tables.data[row * TAB + 64 + col],
                value.clamp(-128, 127) as i8 as u8
            );
        }
    }
    assert!(tables.data[28 * TAB..].iter().all(|&v| v == 0));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:543-578,839-866
// No NCBI counterpart: full-value identity is tested independently of address, including
// in-place replacement, an asymmetric matrix's transpose, declined keys, and recovery.
#[test]
fn adjusted_tables_cache_keys_every_score_and_stays_bounded() {
    let mut scores = [[0; 28]; 28];
    for (q, row) in scores.iter_mut().enumerate() {
        for (s, value) in row.iter_mut().enumerate() {
            *value = ((31 * q + 17 * s) % 41) as i32 - 20;
        }
    }
    scores[0][0] = i16::MIN as i32;
    scores[27][27] = MAX_M;
    let original = scores;
    let mut cache = Rows28TablesCache::default();
    assert!(cache.entry.is_none());

    assert_planes(&mut cache, &scores);
    let address = cache.entry.as_deref().unwrap() as *const Rows28TablesEntry;
    assert_eq!((cache.builds, cache.hits), (1, 0));
    let equal_copy = scores;
    assert_planes(&mut cache, &equal_copy);
    assert_eq!((cache.builds, cache.hits), (1, 1));

    // The same allocation now contains different scores.
    scores[3][7] = 42;
    assert_planes(&mut cache, &scores);
    assert_eq!((cache.builds, cache.hits), (2, 1));
    for q in 0..28 {
        for s in 0..q {
            let value = scores[q][s];
            scores[q][s] = scores[s][q];
            scores[s][q] = value;
        }
    }
    assert_planes(&mut cache, &scores);
    assert_eq!((cache.builds, cache.hits), (3, 1));

    for rejected in [i16::MIN as i32 - 1, i32::MIN, MAX_M + 1, i32::MAX] {
        scores[3][7] = rejected;
        let before = cache.builds;
        assert!(cache.get(&scores).is_none());
        assert!(cache.get(&scores).is_none());
        assert_eq!(cache.builds, before + 1);
    }
    scores = original;
    assert_planes(&mut cache, &scores);
    assert_planes(&mut cache, &scores);
    assert_eq!(
        cache.entry.as_deref().unwrap() as *const Rows28TablesEntry,
        address
    );
    assert!(std::mem::size_of::<Rows28TablesEntry>() <= 8 * 1024);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:500-727,835-959
// No NCBI counterpart: changed and repeated matrices through the original Rows28 source,
// the prepared source (or the original source on a declined key), and the scalar reference.
// Both traversal directions, score-only and traceback, sentinels, fences, 8/16/32-bit dispatch,
// narrow band storage, and packed trace codes retain every returned field and operation.
#[test]
fn adjusted_tables_keep_dp_results_and_fallbacks() {
    let mut rng = Rng(0xA1F4_63D9_102E_8B75);
    let mut cache = Rows28TablesCache::default();
    let (mut before, mut after) = (XdropScratch::new(), XdropScratch::new());
    let (mut prepared, mut declined, mut handled) = (0, 0, 0);
    for case in 0..192 {
        let scale = [1, 32, 150][case % 3];
        let len = 8 + rng.below(88) as usize;
        let mut problem = random_problem(&mut rng, 28, scale, len);
        // Exact -32768 is representable. The separate cases below exercise a lower value.
        for value in &mut problem.m {
            *value = (*value).max(i16::MIN as i32);
        }
        match case % 8 {
            0 => problem.m[27 * 28 + 26] = MAX_M + 1,
            1 => problem.m[27 * 28 + 26] = i16::MIN as i32 - 1,
            2 => problem.m[27 * 28 + 26] = i32::MIN,
            _ => {}
        }
        let mut scores = [[0; 28]; 28];
        for (row, values) in scores.iter_mut().enumerate() {
            values.copy_from_slice(&problem.m[row * 28..(row + 1) * 28]);
        }
        let len1 = problem.q.len();
        let len2 = problem.s.len();
        if len2 == 0 {
            continue;
        }
        let (gap_open, gap_extend) = (11 * scale, scale);
        let x_drop = match case % 4 {
            0 => 38 * scale,
            1 => 90 * scale,
            2 => 50_000,
            _ => 1_000_000,
        };
        let sentinel = case % 5 == 0;
        if sentinel {
            problem.s.push(FENCE_SENTRY);
        } else if case % 5 == 1 && len2 > 4 {
            problem.s[len2 / 2] = FENCE_SENTRY;
        }
        // For a non-traceback call a fence is an out-of-alphabet code, so both paths
        // decline. Its scalar oracle must not index that code into the 28-column matrix.
        for tb in [false, true] {
            for reverse in [false, true] {
                let rd: Vec<_> = if reverse {
                    problem.q.iter().rev().copied().collect()
                } else {
                    problem.q.clone()
                };
                let cd: Vec<_> = if reverse {
                    problem.s.iter().rev().copied().collect()
                } else {
                    problem.s.clone()
                };
                let rows = RowSeq::Bytes {
                    data: &rd,
                    base: if reverse { len1 as isize } else { -1 },
                    step: if reverse { -1 } else { 1 },
                };
                let cols = ColSeq {
                    data: &cd,
                    base: if reverse { cd.len() as isize - 1 } else { 0 },
                    step: if reverse { -1 } else { 1 },
                    zero_from: if sentinel { usize::MAX } else { len2 },
                };
                before.x_nib = case % 2 == 0;
                after.x_nib = before.x_nib;
                before.x_test_rows(Some(128));
                after.x_test_rows(Some(128));
                for _ in 0..2 {
                    let original = Scores::Rows28(&scores);
                    let prepared_scores = match cache.get(&scores) {
                        Some(t) => {
                            prepared += 1;
                            Scores::Tables { t, n: 28 }
                        }
                        None => {
                            declined += 1;
                            original
                        }
                    };
                    let from_cache = matches!(prepared_scores, Scores::Tables { .. });
                    let a = xdrop_align(
                        &rows,
                        &cols,
                        &original,
                        len1,
                        len2,
                        gap_open,
                        gap_extend,
                        x_drop,
                        tb,
                        tb,
                        &mut before,
                    );
                    let b = xdrop_align(
                        &rows,
                        &cols,
                        &prepared_scores,
                        len1,
                        len2,
                        gap_open,
                        gap_extend,
                        x_drop,
                        tb,
                        tb,
                        &mut after,
                    );
                    assert_eq!(a, b, "case {case} tb {tb} reverse {reverse}");
                    assert_eq!(before.ops, after.ops, "case {case} operations");
                    if let Some(got) = b {
                        handled += 1;
                        if from_cache && (tb || !problem.s.iter().any(|&r| r >= 28)) {
                            let want = reference(
                                &problem, len1, len2, gap_open, gap_extend, x_drop, tb, sentinel,
                            );
                            assert_eq!(
                                (got.a_offset, got.b_offset, got.score, got.fence_hit),
                                (want.0, want.1, want.2, want.3),
                                "case {case} scalar reference"
                            );
                            assert_eq!(after.ops, want.4, "case {case} scalar operations");
                            if !got.fence_hit {
                                assert_eq!(got.cells, want.5, "case {case} scalar cells");
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(prepared > 0 && declined > 0);
    assert!(cache.builds > 0 && cache.hits > 0);
    if x_kernels_run() {
        assert!(handled > 100);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:500-727,835-959
// No NCBI counterpart: deterministic dispatch coverage. The dirty row kind proves an 8- or
// 16-bit kernel ran, and the existing thread-local counters prove the wide kernel and its
// ambiguous-entry rejection ran. No global counter or environment mutation is needed.
#[test]
fn adjusted_tables_reach_lane_boundaries_and_preserve_lazy_fallback() {
    if !x_kernels_run() {
        return;
    }
    let mut scores = [[-3; 28]; 28];
    for (i, row) in scores.iter_mut().enumerate() {
        row[i] = 5;
    }
    let letters = vec![1; 32];
    let rows = RowSeq::Bytes {
        data: &letters,
        base: -1,
        step: 1,
    };
    let cols = ColSeq {
        data: &letters,
        base: 0,
        step: 1,
        zero_from: letters.len(),
    };
    let mut cache = Rows28TablesCache::default();
    let (mut before, mut after) = (XdropScratch::new(), XdropScratch::new());
    let (go, ge) = (11, 1);

    // For M=5 and go+ge=12, x=104 is the last eligible 8-bit X-drop; x=105 is not.
    for tb in [false, true] {
        for x_drop in [104, 105] {
            let original = Scores::Rows28(&scores);
            let prepared = Scores::Tables {
                t: cache.get(&scores).unwrap(),
                n: 28,
            };
            let m8 = fits_8bit(&original, go, ge, x_drop);
            assert_eq!(fits_8bit(&prepared, go, ge, x_drop), m8);
            if use_8bit() {
                assert_eq!(m8, if x_drop == 104 { Some(5) } else { None });
            }
            let a = xdrop_align(
                &rows,
                &cols,
                &original,
                32,
                32,
                go,
                ge,
                x_drop,
                tb,
                tb,
                &mut before,
            );
            let b = xdrop_align(
                &rows, &cols, &prepared, 32, 32, go, ge, x_drop, tb, tb, &mut after,
            );
            assert!(a.is_some());
            assert_eq!(a, b);
            assert_eq!(before.ops, after.ops);
            if m8.is_some() {
                assert!(before.dirty8 > 0 && after.dirty8 > 0);
                assert_eq!((before.dirty, after.dirty), (0, 0));
            } else {
                assert!(before.dirty > 0 && after.dirty > 0);
                assert_eq!((before.dirty8, after.dirty8), (0, 0));
            }
        }
    }

    // A maximum in an unused row keeps the clamp bound above 50,000 at length 32.
    // The ordinary visited score remains 5, so the fixture itself stays short and bounded.
    scores[27][27] = MAX_M;
    if x_dp32() {
        for ambiguous in [false, true] {
            scores[1][1] = if ambiguous { i16::MIN as i32 } else { 5 };
            for tb in [false, true] {
                let original = Scores::Rows28(&scores);
                let prepared = Scores::Tables {
                    t: cache.get(&scores).unwrap(),
                    n: 28,
                };
                for source in [&original, &prepared] {
                    let x = x_drop_for_lanes(source, 32, 32, go, ge, 50_000);
                    assert!(!fits_16bit(go, ge, x));
                }
                let runs = X32_RUNS.with(|n| n.get());
                let amb = X32_AMB.with(|n| n.get());
                let a = xdrop_align(
                    &rows,
                    &cols,
                    &original,
                    32,
                    32,
                    go,
                    ge,
                    50_000,
                    tb,
                    tb,
                    &mut before,
                );
                let b = xdrop_align(
                    &rows, &cols, &prepared, 32, 32, go, ge, 50_000, tb, tb, &mut after,
                );
                assert_eq!(X32_RUNS.with(|n| n.get()) - runs, 2);
                assert_eq!(
                    X32_AMB.with(|n| n.get()) - amb,
                    if ambiguous { 2 } else { 0 }
                );
                assert_eq!(a, b);
                assert_eq!(before.ops, after.ops);
                assert_eq!(a.is_none(), ambiguous);
            }
        }
    }

    // Rejecting the cache must not reject a DP call which never visits the unsuitable row.
    scores[1][1] = 5;
    for rejected in [i16::MIN as i32 - 1, MAX_M + 1] {
        scores[27][26] = rejected;
        assert!(cache.get(&scores).is_none());
        let source = Scores::Rows28(&scores);
        let got = xdrop_align(
            &rows, &cols, &source, 32, 32, go, ge, 38, true, true, &mut after,
        );
        assert!(
            got.is_some(),
            "the original lazy-row path must remain available"
        );
    }
}
