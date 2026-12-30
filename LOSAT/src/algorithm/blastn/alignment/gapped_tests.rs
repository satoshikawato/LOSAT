use super::blast_get_start_for_gapped_alignment_nucl;

// `x_same_matrix_fold` (wasm32's `x_same_matrix`) against the slice comparison: equal matrices,
// and a matrix that differs from the cached one in one cell by one bit (every cell, every bit),
// or in its sign.
#[test]
fn x_same_matrix_is_the_slice_comparison() {
    use super::{x_same_matrix, x_same_matrix_fold};
    let mut cached = [0i32; 256];
    for (k, v) in cached.iter_mut().enumerate() {
        *v = (k as i32 % 7) - 3;
    }
    cached[15] = i32::MIN / 2;
    let same = cached;
    assert!(x_same_matrix_fold(&cached, &same));
    assert!(x_same_matrix(&cached, &same));
    assert_eq!(x_same_matrix_fold(&cached, &same), cached[..] == same[..]);
    for cell in 0..256 {
        for bit in 0..32 {
            let mut other = cached;
            other[cell] ^= 1i32 << bit;
            assert!(
                !x_same_matrix_fold(&cached, &other),
                "cell {cell} bit {bit}"
            );
            assert!(!x_same_matrix(&cached, &other), "cell {cell} bit {bit}");
            assert_eq!(x_same_matrix_fold(&cached, &other), cached[..] == other[..]);
        }
        let mut other = cached;
        other[cell] = other[cell].wrapping_neg().wrapping_sub(1);
        assert_eq!(x_same_matrix_fold(&cached, &other), cached[..] == other[..]);
    }
}

// `x_prepare_matrix`: a scratch keeps its tables and bounds for a copy of its matrix and for one of
// another making with the same scores, whose `id` it takes, and makes them again for other scores,
// each time with the scores it is given; two makings never share an `id`.
#[test]
fn a_scratch_knows_its_matrix_by_id_and_by_scores() {
    use super::{build_blastna_matrix, x_prepare_matrix, XMatrix};
    let tables = |x: &XMatrix| x.tables.as_deref().map(std::ptr::from_ref);
    let (first, again, other) = (
        build_blastna_matrix(2, -3),
        build_blastna_matrix(2, -3),
        build_blastna_matrix(1, -2),
    );
    assert_ne!(first.id, again.id);
    assert_eq!(*first, *again);
    let mut slot = None;
    let made = tables(x_prepare_matrix(&mut slot, &first));
    assert_eq!(made.is_some(), crate::utils::xdrop_simd::KERNEL_COMPILED);
    let _ = x_prepare_matrix(&mut slot, &first).bounds();
    let copy = first;
    for matrix in [&copy, &again, &again, &first] {
        let x = x_prepare_matrix(&mut slot, matrix);
        assert_eq!((x.matrix.id, tables(x)), (matrix.id, made));
        assert!(x.bounds.is_some());
    }
    for matrix in [&other, &first, &other] {
        let x = x_prepare_matrix(&mut slot, matrix);
        assert_eq!((x.matrix.id, **x.matrix), (matrix.id, **matrix));
        assert!(x.bounds.is_none());
        assert_eq!(x.bounds().high, matrix[0]);
    }
}

// A final X-drop far past the sequences (`-xdrop_gap_final 1e9`, raw 1.1e9 with 2/-3 5/2)
// gives the report of a saturated one (1e4 bits, NCBI 2.17.0 line RG X1b probe `b2.A.*`)
// and holds only the cells that NCBI touches: `N + 1` DP cells (or the first 1000) and rows of
// at most `N + 2` cells, not `x_dropoff / gap_extend` of each.
#[test]
fn a_large_final_x_drop_holds_only_the_sequences_cells() {
    let mut state = 12345u32;
    let mut base = || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
        ((state >> 16) & 3) as u8
    };
    let q: Vec<u8> = (0..300).map(|_| base()).collect();
    let mut s = q.clone();
    for i in (7..300).step_by(11) {
        s[i] = (s[i] + 1) & 3;
    }
    s.drain(150..153);
    let n = s.len();
    let matrix = super::build_blastna_matrix(2, -3);
    let run = |x_drop: i32| {
        let mut scratch = super::GapAlignScratch::new();
        let out = super::extend_gapped_one_direction_with_traceback_with_scratch(
            &q,
            &s,
            2,
            -3,
            &matrix,
            5,
            2,
            x_drop,
            &mut scratch,
        );
        (out, scratch)
    };
    let (saturated, _) = run(11_088);
    let (large, scratch) = run(1_100_000_000);
    assert_eq!(large, saturated);
    assert_eq!(scratch.dp_mem.len(), 1000);
    // No NCBI counterpart: the vector kernels run this X-drop as the clamp's `R`
    // (`xdrop_simd::x_drop_for_lanes`, `LOSAT_X_DP32`) and leave the scalar port's count as it
    // was; the scalar port itself, which answers without them (other targets,
    // `LOSAT_X_DP32=0`) and for the calls they decline, keeps NCBI's count with only the
    // sequences' cells (below).
    if crate::utils::xdrop_simd::x_kernels_run() && crate::utils::xdrop_simd::x_dp32() {
        assert_eq!(scratch.dp_mem_alloc, 1000);
    }
    let run_scalar = |x_drop: i32| {
        let mut scratch = super::GapAlignScratch::new();
        let out = super::extend_gapped_one_direction_with_traceback_scalar(
            &q,
            &s,
            2,
            -3,
            &matrix,
            5,
            2,
            x_drop,
            &mut scratch,
        );
        (out, scratch)
    };
    let (large, scratch) = run_scalar(1_100_000_000);
    assert_eq!(large, saturated);
    assert_eq!(scratch.dp_mem.len(), 1000);
    assert!(scratch.dp_mem_alloc > 500_000_000);
    assert!(scratch.trace_rows.iter().all(|row| row.len() <= n + 2));
    assert!(scratch
        .trace_rows
        .iter()
        .all(|row| row.capacity() <= 3 * (n + 2)));
}

fn blastna(bases: &str) -> Vec<u8> {
    bases
        .bytes()
        .map(|base| match base {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        })
        .collect()
}

// The backward identity run reaches the first subject base before the first
// query base: NCBI stops on the subject's leading sentinel.
#[test]
fn gapped_start_stops_at_the_subject_start() {
    let query = blastna("GGGGGACGT");
    let subject = blastna("ACGTCCCC");
    let query = crate::algorithm::blastn::alignment::ContextQuery {
        buf: &query,
        start: 0,
        len: query.len() as i32,
    };
    let start = blast_get_start_for_gapped_alignment_nucl(query, &subject, 5, 9, 0, 4, 5, 0);
    assert_eq!(start, (7, 2));
}

// The forward identity run reaches the subject end before the query end:
// NCBI stops on the subject's trailing sentinel.
#[test]
fn gapped_start_stops_at_the_subject_end() {
    let query = blastna("ACGTACGTAA");
    let subject = blastna("ACGTACGT");
    let query = crate::algorithm::blastn::alignment::ContextQuery {
        buf: &query,
        start: 0,
        len: query.len() as i32,
    };
    let start = blast_get_start_for_gapped_alignment_nucl(query, &subject, 0, 10, 0, 8, 0, 0);
    assert_eq!(start, (4, 4));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2986-3003
// Both sides of `LOSAT_X_DP32` in one process: with X-drops past the 16-bit lanes (50,000, 1e6
// and 2^31 - 300) and scores large enough for the 32-bit lanes on short sequences (reward
// 1,000, penalty -1,500, gap costs 2,500 / 1,000), the dispatched extensions (the packed
// score-only `s_BlastAlignPackedNucl`, left and right of the seed as
// `extend_gapped_heuristic_with_scratch` calls them, and the traceback `ALIGN_EX` forward:
// the 32-bit lanes) give what the scalar ports give (`blast_align_packed_nucl_scalar`,
// `extend_gapped_one_direction_with_traceback_scalar`: what `LOSAT_X_DP32=0` runs).
#[test]
fn wide_lanes_give_the_scalar_ports_results() {
    let matrix = super::build_blastna_matrix(1000, -1500);
    let (gap_open, gap_extend) = (2500, 1000);
    let mut state = 0x9E37_79B9u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let runs = crate::utils::xdrop_simd::X32_RUNS.with(|n| n.get());
    for case in 0..12 {
        let len = 80 + next(400) as usize;
        let q: Vec<u8> = (0..len).map(|_| next(4) as u8).collect();
        let mut s = Vec::with_capacity(len + 8);
        for (i, &c) in q.iter().enumerate() {
            match next(50) {
                0 => s.extend([c, next(4) as u8]),
                1 if i > 0 => {}
                2..=5 => s.push(next(4) as u8),
                _ => s.push(c),
            }
        }
        // NCBI2NA: four bases a byte, the first in the high bits
        let mut packed = vec![0u8; s.len() / 4 + 1];
        for (k, &b) in s.iter().enumerate() {
            packed[k / 4] |= b << (2 * (3 - k % 4));
        }
        let (qs, ss) = (len / 2, (len / 2).min(s.len() - 8));
        let adjustment = super::COMPRESSION_RATIO - (ss % super::COMPRESSION_RATIO);
        let (q_length, s_length) = (qs + adjustment, ss + adjustment);
        for x_drop in [50_000, 1_000_000, i32::MAX - 300] {
            let packed_calls = [
                (q_length, s_length, 0, true, 0),
                (
                    q.len() - q_length,
                    s.len() - s_length,
                    q_length as isize - 1,
                    false,
                    ((s_length + 3) / super::COMPRESSION_RATIO) as isize - 1,
                ),
            ];
            for (query_len, subject_len, query_offset, reverse, byte_offset) in packed_calls {
                let (mut a, mut b) = (super::GapAlignScratch::new(), super::GapAlignScratch::new());
                let got = super::blast_align_packed_nucl_with_scratch(
                    &q,
                    &packed,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    reverse,
                    byte_offset,
                    &mut a,
                );
                let want = super::blast_align_packed_nucl_scalar(
                    &q,
                    &packed,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    reverse,
                    byte_offset,
                    &mut b,
                );
                assert_eq!(
                    got, want,
                    "case {case} x {x_drop} reverse {reverse}: score only"
                );
            }
            let (mut a, mut b) = (super::GapAlignScratch::new(), super::GapAlignScratch::new());
            let got = super::extend_gapped_one_direction_with_traceback_with_scratch(
                &q[qs..],
                &s[ss..],
                1000,
                -1500,
                &matrix,
                gap_open,
                gap_extend,
                x_drop,
                &mut a,
            );
            let want = super::extend_gapped_one_direction_with_traceback_scalar(
                &q[qs..],
                &s[ss..],
                1000,
                -1500,
                &matrix,
                gap_open,
                gap_extend,
                x_drop,
                &mut b,
            );
            assert_eq!(got, want, "case {case} x {x_drop}: traceback");
        }
    }
    if crate::utils::xdrop_simd::x_kernels_run() && crate::utils::xdrop_simd::x_dp32() {
        let runs = crate::utils::xdrop_simd::X32_RUNS.with(|n| n.get()) - runs;
        assert!(runs > 80, "the 32-bit lanes ran {runs} times");
    }
}

/// A blastn-like problem for the scalar ports: a query of random bases and a subject made from it
/// with substitutions, insertions and deletions, the subject also packed four bases a byte
/// (NCBI2NA, the first in the high bits), and a seed in the middle, on the subject letter that
/// the query letter became, with 8 unchanged letters on each side.
fn port_problem(next: &mut impl FnMut(u32) -> u32) -> (Vec<u8>, Vec<u8>, Vec<u8>, usize, usize) {
    let len = 60 + next(240) as usize;
    let q: Vec<u8> = (0..len).map(|_| next(4) as u8).collect();
    let qs = len / 2;
    let mut ss = 0;
    let mut s = Vec::with_capacity(len + 8);
    for (i, &c) in q.iter().enumerate() {
        if i.abs_diff(qs) <= 8 {
            if i == qs {
                ss = s.len();
            }
            s.push(c);
            continue;
        }
        match next(40) {
            0 => s.extend([c, next(4) as u8]),
            1 if i > 0 => {}
            2..=5 => s.push(next(4) as u8),
            _ => s.push(c),
        }
    }
    assert!(ss + 8 <= s.len());
    let mut packed = vec![0u8; s.len() / 4 + 1];
    for (k, &b) in s.iter().enumerate() {
        packed[k / 4] |= b << (2 * (3 - k % 4));
    }
    (q, s, packed, qs, ss)
}

/// The two packed score-only calls of a seed (left of it reversed, right of it forward), as
/// `extend_gapped_heuristic_with_scratch` makes them: (query length, subject length, query
/// offset, reverse, subject byte offset).
fn packed_calls(
    q: &[u8],
    s: &[u8],
    qs: usize,
    ss: usize,
) -> [(usize, usize, isize, bool, isize); 2] {
    let adjustment = super::COMPRESSION_RATIO - (ss % super::COMPRESSION_RATIO);
    let (q_length, s_length) = (qs + adjustment, ss + adjustment);
    [
        (q_length, s_length, 0, true, 0),
        (
            q.len() - q_length,
            s.len() - s_length,
            q_length as isize - 1,
            false,
            ((s_length + 3) / super::COMPRESSION_RATIO) as isize - 1,
        ),
    ]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3063-3105,3146-3172
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:423-429,476-489,601-628
// PD-LOSAT-NCBI-DEFECTS exception #2251 (Owner 2026-12-22 13:49 JST 「推奨通り」: Q-BN-INTMAX=A).
// Gap costs whose sums pass `Int4` in NCBI's loops (2147483647/2147483647, 1073741823/1073741824,
// 536870912/536870912, 500000000/500000000) give, on these problems (whose scores stay far below
// the gap costs), in each scalar port and through the dispatch of the vector kernels, the results
// of the nearby gap costs 100000000/100000000, which the `Int4` instance holds: the same offsets,
// scores, cells and edit scripts, and traceback rows of the same lengths (the band does not
// spread: the 64-bit minus infinity stays below every X-drop threshold). Before the exception the
// sums overflowed: a debug build panicked at them, and NCBI BLAST+ 2.17.0 writes no hits or aborts.
#[test]
fn scalar_ports_past_int4_give_the_results_of_nearby_gap_costs() {
    let matrix = super::build_blastna_matrix(2, -3);
    let near = (100_000_000, 100_000_000);
    let bounds = super::MatrixBounds::of(&matrix);
    assert!(super::dp_fits_int4(near.0, near.1, 110, bounds, 300, 300, [&[], &[]]).is_some());
    let far = [
        (i32::MAX, i32::MAX),
        (1_073_741_823, 1_073_741_824),
        (536_870_912, 536_870_912),
        (500_000_000, 500_000_000),
    ];
    let mut state = 0x2545_F491u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let rows = |sc: &super::GapAlignScratch| -> Vec<usize> {
        sc.trace_rows[..sc.trace_rows_used]
            .iter()
            .map(Vec::len)
            .collect()
    };
    for case in 0..6 {
        let (q, s, packed, qs, ss) = port_problem(&mut next);
        for x_drop in [16, 33, 110] {
            for (gap_open, gap_extend) in far {
                assert!(gap_bound_sum(gap_open, gap_extend) > 1 << 30);
                let what = format!("case {case} x {x_drop} gap costs {gap_open}/{gap_extend}");
                for (query_len, subject_len, query_offset, reverse, byte_offset) in
                    packed_calls(&q, &s, qs, ss)
                {
                    let packed_run = |(go, ge): (i32, i32), simd: bool| {
                        let mut sc = super::GapAlignScratch::new();
                        let port = if simd {
                            super::blast_align_packed_nucl_with_scratch
                        } else {
                            super::blast_align_packed_nucl_scalar
                        };
                        port(
                            &q,
                            &packed,
                            query_len,
                            subject_len,
                            query_offset,
                            &matrix,
                            go,
                            ge,
                            x_drop,
                            reverse,
                            byte_offset,
                            &mut sc,
                        )
                    };
                    let want = packed_run(near, false);
                    assert!(
                        want.2 > 0,
                        "{what}: the near score-only extension found nothing"
                    );
                    let got = packed_run((gap_open, gap_extend), false);
                    assert_eq!(
                        got, want,
                        "{what} reverse {reverse}: score-only scalar port"
                    );
                    let got = packed_run((gap_open, gap_extend), true);
                    assert_eq!(got, want, "{what} reverse {reverse}: score-only dispatch");
                }

                // the forward half of a traceback
                let forward = |(go, ge): (i32, i32), simd: bool| {
                    let mut sc = super::GapAlignScratch::new();
                    let port = if simd {
                        super::extend_gapped_one_direction_with_traceback_with_scratch
                    } else {
                        super::extend_gapped_one_direction_with_traceback_scalar
                    };
                    let out = port(&q[qs..], &s[ss..], 2, -3, &matrix, go, ge, x_drop, &mut sc);
                    (out, rows(&sc))
                };
                let (want, want_rows) = forward(near, false);
                assert!(
                    want.2 > 0,
                    "{what}: the near forward traceback found nothing"
                );
                let (got, got_rows) = forward((gap_open, gap_extend), false);
                assert_eq!(got, want, "{what}: forward traceback scalar port");
                assert_eq!(got_rows, want_rows, "{what}: forward traceback rows");
                assert_eq!(
                    forward((gap_open, gap_extend), true).0,
                    want,
                    "{what}: forward dispatch"
                );

                // the reverse half of a traceback, the seed included
                let (len1, len2) = (qs + 1, ss + 1);
                let mut sc = super::GapAlignScratch::new();
                let want = super::extend_gapped_reverse_with_traceback_scalar(
                    &q, &s, len1, len2, &matrix, near.0, near.1, x_drop, &mut sc,
                );
                let want_rows = rows(&sc);
                assert!(
                    want.2 > 0,
                    "{what}: the near reverse traceback found nothing"
                );
                let mut sc = super::GapAlignScratch::new();
                let got = super::extend_gapped_reverse_with_traceback_scalar(
                    &q, &s, len1, len2, &matrix, gap_open, gap_extend, x_drop, &mut sc,
                );
                assert_eq!(got, want, "{what}: reverse traceback scalar port");
                assert_eq!(rows(&sc), want_rows, "{what}: reverse traceback rows");
                let mut sc = super::GapAlignScratch::new();
                let got = super::extend_gapped_one_direction_with_traceback_ex_with_scratch(
                    &q, &s, len1, len2, 2, -3, &matrix, gap_open, gap_extend, x_drop, true, &mut sc,
                );
                assert_eq!(got, want, "{what}: reverse traceback dispatch");

                // both halves, with the trimmed ends (`extend_gapped_heuristic_with_traceback_with_scratch`)
                let both = |(go, ge): (i32, i32)| {
                    let mut sc = super::GapAlignScratch::new();
                    super::extend_gapped_heuristic_with_traceback_with_scratch(
                        &q, &s, qs, ss, 1, 2, -3, &matrix, go, ge, x_drop, &mut sc,
                    )
                };
                assert_eq!(
                    both((gap_open, gap_extend)),
                    both(near),
                    "{what}: traceback"
                );
            }
        }
    }
}

/// `2 * (gap_open + gap_extend) + gap_extend`, the sum of the gap costs that `dp_fits_int4` bounds
/// by 2^30.
fn gap_bound_sum(gap_open: i32, gap_extend: i32) -> i64 {
    2 * (i64::from(gap_open) + i64::from(gap_extend)) + i64::from(gap_extend)
}

// No NCBI counterpart: the bounds of the `Int4` instance (`dp_fits_int4`) at their edges: the gap
// costs (at the X-drop of the loops, `gap_open + gap_extend`), the X-drop of the loops plus the
// largest score (below 2^30: the walk unchecked; from 2^30 on, where NCBI's `MININT` can pass the
// X-drop test, the walk checked while the X-drop stays `max(goe + gap_extend, -low)` below 2^31,
// `low` the lowest score of the letters the call is given, `MININT` where they hold the gap letter
// or a code past it, and NCBI's count of extra cells, `x / gap_extend + 3`, stays in `Int4`), a
// score below `MININT`, and the reach of the scores: `room = 2^31 - 1 - max_m`,
// under which `max_m * min(m, n)` lets every row run at once (`rise` 0) and past which the rows run
// counted by the best score (`rise` the largest score), the same with `x + goe` below or past 2^30
// (the X-drop difference does not bound the reach: the `Int4` instance sees it leave `Int4`,
// `DpScore::below_best`).
#[test]
fn dp_fits_int4_bounds_the_gap_costs_the_x_drop_and_the_scores() {
    use super::{build_blastna_matrix, dp_fits_int4, MatrixBounds, GAP_MININT};
    let m23 = MatrixBounds::of(&build_blastna_matrix(2, -3));
    let fits = |go: i32, ge: i32| dp_fits_int4(go, ge, 0, m23, 1000, 1000, [&[], &[]]).is_some();
    // 2 * (536870909 + 2) + 2 = 2^30
    assert!(fits(536_870_909, 2));
    assert!(!fits(536_870_910, 2));
    assert!(fits(1 << 29, 0));
    assert!(!fits(1 << 29, 1));
    assert!(fits(0, 0));
    assert!(fits(5, 2));
    assert!(fits(100_000_000, 100_000_000));
    assert!(!fits(400_000_000, 400_000_000));
    assert!(!fits(i32::MAX, i32::MAX));
    assert!(!fits(i32::MAX, 0));
    assert!(!fits(-1, 2));
    assert!(!fits(2, -1));

    // the X-drop: with x + 2 below 2^30 the walk unchecked, from 2^30 on checked while x + max(5 +
    // 2 + 2, 3) stays at or below 2^31, and with the gap letter (or a code past it) among the
    // letters while x + 2^30 does
    let walk = |x: i32, letters: [&[u8]; 2]| {
        dp_fits_int4(5, 2, x, m23, 1000, 1000, letters).map(|r| r.walk_checked)
    };
    let acgt: &[u8] = &[0, 1, 2, 3, 14];
    assert_eq!(walk((1 << 30) - 3, [&[], &[]]), Some(false));
    assert_eq!(walk((1 << 30) - 3, [acgt, &[15]]), Some(false));
    assert_eq!(walk((1 << 30) - 2, [&[], &[]]), Some(true));
    assert_eq!(walk(i32::MAX - 8, [acgt, acgt]), Some(true));
    assert_eq!(walk(i32::MAX - 7, [acgt, acgt]), None);
    assert_eq!(walk(i32::MAX, [&[], &[]]), None);
    assert_eq!(walk(1 << 30, [acgt, &[0, 15]]), Some(true));
    assert_eq!(walk((1 << 30) + 1, [acgt, &[0, 15]]), None);
    assert_eq!(walk((1 << 30) + 1, [&[0, 15], acgt]), None);
    assert_eq!(walk((1 << 30) + 1, [acgt, &[super::FENCE_SENTRY]]), None);
    assert_eq!(walk((1 << 30) + 1, [acgt, acgt]), Some(true));
    // the lowest score of the letters: 2/-1000 gives -1000 (above the gap costs' 9)
    let m2k = MatrixBounds::of(&build_blastna_matrix(2, -1000));
    assert_eq!((m2k.low, m2k.low_letters, m2k.high), (GAP_MININT, -1000, 2));
    for (x, fits) in [(i32::MAX - 999, true), (i32::MAX - 998, false)] {
        let r = dp_fits_int4(5, 2, x, m2k, 1000, 1000, [acgt, acgt]);
        assert_eq!(r.map(|r| r.walk_checked), fits.then_some(true), "x {x}");
    }
    // NCBI's count of extra cells, x / gap_extend + 3, which the `Int4` instance forms in `Int4`
    // (review RV_IMX9 R9-1): at 0/1 and 1/-1 the sums' bound lets x + max(0 + 1 + 1, 1) reach 2^31,
    // and the count leaves `Int4` from x = 2^31 - 3 on
    let m11 = MatrixBounds::of(&build_blastna_matrix(1, -1));
    assert_eq!((m11.low_letters, m11.high), (-1, 1));
    for (x, fits) in [
        (i32::MAX - 3, true),
        (i32::MAX - 2, false),
        (i32::MAX - 1, false),
    ] {
        let r = dp_fits_int4(0, 1, x, m11, 1000, 1000, [acgt, acgt]);
        assert_eq!(r.map(|r| r.walk_checked), fits.then_some(true), "x {x}");
    }
    // the X-drop of the loops is at least gap_open + gap_extend
    assert_eq!(walk(-1, [&[], &[]]), Some(false));

    // the reach: (room, rise)
    let reach = |go: i32, ge: i32, x: i32, bounds: MatrixBounds, m: usize, n: usize| {
        dp_fits_int4(go, ge, x, bounds, m, n, [&[], &[]]).map(|r| (r.room, r.rise))
    };
    // room = 2^31 - 1 - 2 = 2147483645, and 2 * 1073741822 = 2147483644 <= room < 2 * 1073741823
    let room = (1 << 31) - 3;
    assert_eq!(
        reach(5, 2, 0, m23, 1_073_741_822, usize::MAX),
        Some((room, 0))
    );
    assert_eq!(
        reach(5, 2, 0, m23, 1_073_741_823, 1_073_741_823),
        Some((room, 2))
    );
    assert_eq!(reach(5, 2, 0, m23, 1_073_741_823, 5), Some((room, 0)));
    // with x + goe past 2^30 (1300000000) the same room and the same edge
    for (len, rise) in [(1_073_741_822, 0), (1_073_741_823, 2)] {
        assert_eq!(
            reach(300_000_000, 100_000_000, 900_000_000, m23, len, len),
            Some((room, rise))
        );
    }
    // room = 2^31 - 1 - 1000 = 2147482647, and 1000 * 2147482 <= room < 1000 * 2147483
    let m1000 = MatrixBounds::of(&build_blastna_matrix(1000, -1500));
    for (len, rise) in [(2_147_482, 0), (2_147_483, 1000)] {
        assert_eq!(
            reach(2500, 1000, 50_000, m1000, len, 4_000_000),
            Some((2_147_482_647, rise))
        );
    }

    // a score below NCBI's `MININT` (the gap letter's is `MININT`)
    let mut low = *build_blastna_matrix(2, -3);
    assert!(low.iter().all(|&v| v >= GAP_MININT));
    low[1] = GAP_MININT;
    assert!(dp_fits_int4(5, 2, 0, MatrixBounds::of(&low), 1000, 1000, [&[], &[]]).is_some());
    low[1] = GAP_MININT - 1;
    assert!(dp_fits_int4(5, 2, 0, MatrixBounds::of(&low), 1000, 1000, [&[], &[]]).is_none());
}

// No NCBI counterpart: below the bound the two instances of each scalar port (`DpScore`: NCBI's
// `Int4` with its `MININT`, and 64 bits with a deeper minus infinity) give the same results on
// random problems, at gap costs of NCBI's tables and past them and at X-drops up to 50,000 (the
// argument of `dp_fits_int4`).
#[test]
fn int4_and_wide_instances_agree_below_the_bound() {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward,
        extend_gapped_reverse_with_traceback_scalar_as as reverse_half,
    };
    let mut state = 0x7F4A_7C15u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let scores = [(2, -3), (1, -2), (1, -3), (5, -4)];
    let gap_costs = [
        (5, 2),
        (2, 2),
        (0, 4),
        (6, 4),
        (3, 3),
        (0, 0),
        (40_000, 40_000),
    ];
    for case in 0..24 {
        let (q, s, packed_s, qs, ss) = port_problem(&mut next);
        let (reward, penalty) = scores[case % scores.len()];
        let matrix = super::build_blastna_matrix(reward, penalty);
        for (gap_open, gap_extend) in gap_costs {
            let bounds = super::MatrixBounds::of(&matrix);
            let reach =
                super::dp_fits_int4(gap_open, gap_extend, 50_000, bounds, 300, 300, [&[], &[]]);
            assert!(reach.is_some_and(|r| r.rise == 0), "every row at once");
            for x_drop in [10, 30, 100, 1000, 50_000] {
                let what =
                    format!("case {case} {reward}/{penalty} {gap_open}/{gap_extend} x {x_drop}");
                for (query_len, subject_len, query_offset, rev, byte_offset) in
                    packed_calls(&q, &s, qs, ss)
                {
                    let (mut a, mut b) =
                        (super::GapAlignScratch::new(), super::GapAlignScratch::new());
                    let narrow = packed::<i32>(
                        &q,
                        &packed_s,
                        query_len,
                        subject_len,
                        query_offset,
                        &matrix,
                        gap_open,
                        gap_extend,
                        x_drop,
                        rev,
                        byte_offset,
                        super::EVERY_ROW,
                        &mut a,
                    );
                    let wide = packed::<i64>(
                        &q,
                        &packed_s,
                        query_len,
                        subject_len,
                        query_offset,
                        &matrix,
                        gap_open,
                        gap_extend,
                        x_drop,
                        rev,
                        byte_offset,
                        super::EVERY_ROW,
                        &mut b,
                    );
                    assert_eq!(wide, narrow, "{what} reverse {rev}: score only");
                }
                let (mut a, mut b) = (super::GapAlignScratch::new(), super::GapAlignScratch::new());
                let narrow = forward::<i32>(
                    &q[qs..],
                    &s[ss..],
                    reward,
                    penalty,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    super::EVERY_ROW,
                    &mut a,
                );
                let wide = forward::<i64>(
                    &q[qs..],
                    &s[ss..],
                    reward,
                    penalty,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    super::EVERY_ROW,
                    &mut b,
                );
                assert_eq!(wide, narrow, "{what}: forward traceback");
                let (mut a, mut b) = (super::GapAlignScratch::new(), super::GapAlignScratch::new());
                let narrow = reverse_half::<i32>(
                    &q,
                    &s,
                    qs + 1,
                    ss + 1,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    super::EVERY_ROW,
                    &mut a,
                );
                let wide = reverse_half::<i64>(
                    &q,
                    &s,
                    qs + 1,
                    ss + 1,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    super::EVERY_ROW,
                    &mut b,
                );
                assert_eq!(wide, narrow, "{what}: reverse traceback");
            }
        }
    }
}

/// What a traceback port returns: (query letters, subject letters, score, matches, mismatches,
/// gap openings, gap letters, edit script).
type TracebackOut = (
    usize,
    usize,
    i32,
    usize,
    usize,
    usize,
    usize,
    Vec<crate::common::GapEditOp>,
);

/// BLASTNA codes of a string of A, C, G and T.
fn nt_codes(text: &str) -> Vec<u8> {
    text.bytes()
        .map(|c| match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            _ => 3,
        })
        .collect()
}

/// The bases packed four a byte (NCBI2NA, the first in the high bits).
fn nt_packed(bases: &[u8]) -> Vec<u8> {
    let mut packed = vec![0u8; bases.len() / 4 + 1];
    for (k, &b) in bases.iter().enumerate() {
        packed[k / 4] |= b << (2 * (3 - k % 4));
    }
    packed
}

/// `f`, a run of a scalar port on `Int4Checked` (NCBI's values), and whether NCBI's C code
/// defines it: no sum past `Int4` and no traceback step outside its cells.
fn ncbi_run<R>(f: impl FnOnce() -> R) -> (R, bool) {
    super::NCBI_UNDEFINED.set(false);
    let r = f();
    (r, !super::NCBI_UNDEFINED.get())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:58,423-429,476-489,559-628
// PD-LOSAT-NCBI-DEFECTS exception #2251 holds only where NCBI's sums leave `Int4`: between 2^30
// and 2^31 (`2 * (gap_open + gap_extend) + gap_extend`), where they fit, the scalar ports give
// NCBI's `Int4` results, `MININT`-driven ones included. In this forward traceback (scores 3/-4
// times 35791394, gap costs 839097848/143165576, X-drop 1081279814) NCBI's `MININT` (-2^30)
// passes the X-drop test and decides the best cell: score 715827876 at (35, 34), where the 64-bit
// loops' deeper minus infinity gives 664140700 (line RG-XT's model of ALIGN_EX, 2026-12-22). The
// same problem as score only on the packed subject (rows the subject) and as the reverse half on
// the reversed sequences. The vector kernels decline it (scores past `MAX_M32`).
#[test]
fn band_gap_costs_keep_ncbis_mininit_decisions() {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward,
        extend_gapped_reverse_with_traceback_scalar_as as reverse_half, GapAlignScratch,
        Int4Checked, EVERY_ROW,
    };
    let (reward, penalty) = (107_374_182, -143_165_576);
    let (go, ge, x) = (839_097_848, 143_165_576, 1_081_279_814);
    assert!(gap_bound_sum(go, ge) > 1 << 30);
    assert!(gap_bound_sum(go, ge) <= i64::from(i32::MAX));
    let matrix = super::build_blastna_matrix(reward, penalty);
    let q = nt_codes("AAAACCACCCCACACCCAAAACCAACCAACACACCA");
    let s = nt_codes("CAACAACCCCAAACACCAAACCCAACCACACACC");
    let tb = |run: &dyn Fn(&mut GapAlignScratch) -> TracebackOut| {
        let mut sc = GapAlignScratch::new();
        let out = run(&mut sc);
        let rows: Vec<usize> = sc.trace_rows[..sc.trace_rows_used]
            .iter()
            .map(Vec::len)
            .collect();
        (out, rows)
    };

    // forward half
    let int4 = tb(&|sc| {
        forward::<i32>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!((int4.0 .0, int4.0 .1, int4.0 .2), (35, 34, 715_827_876));
    let wide = tb(&|sc| {
        forward::<i64>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!((wide.0 .0, wide.0 .1, wide.0 .2), (35, 34, 664_140_700));
    let (checked, defined) = ncbi_run(|| {
        tb(&|sc| {
            forward::<Int4Checked>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc)
                .unwrap()
        })
    });
    assert!(defined, "NCBI's sums stay in Int4 here");
    assert_eq!(checked, int4);
    let got = tb(&|sc| {
        super::extend_gapped_one_direction_with_traceback_scalar(
            &q, &s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, int4, "forward scalar port");
    let got = tb(&|sc| {
        super::extend_gapped_one_direction_with_traceback_with_scratch(
            &q, &s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, int4, "forward dispatch");

    // reverse half of the reversed problem
    let (qr, sr): (Vec<u8>, Vec<u8>) = (
        q.iter().rev().copied().collect(),
        s.iter().rev().copied().collect(),
    );
    let (n1, n2) = (q.len(), s.len());
    let int4_rev =
        tb(&|sc| reverse_half::<i32>(&qr, &sr, n1, n2, &matrix, go, ge, x, EVERY_ROW, sc).unwrap());
    assert_eq!(int4_rev.0 .2, 715_827_876);
    let got = tb(&|sc| {
        super::extend_gapped_reverse_with_traceback_scalar(&qr, &sr, n1, n2, &matrix, go, ge, x, sc)
    });
    assert_eq!(got, int4_rev, "reverse scalar port");
    let got = tb(&|sc| {
        super::extend_gapped_one_direction_with_traceback_ex_with_scratch(
            &qr, &sr, n1, n2, reward, penalty, &matrix, go, ge, x, true, sc,
        )
    });
    assert_eq!(got, int4_rev, "reverse dispatch");

    // score only, packed subject (rows: the subject, here `q`)
    let pq = nt_packed(&q);
    let so = |run: &dyn Fn(&mut GapAlignScratch) -> (usize, usize, i32, usize)| {
        run(&mut GapAlignScratch::new())
    };
    let int4 = so(&|sc| {
        packed::<i32>(
            &s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, EVERY_ROW, sc,
        )
        .unwrap()
    });
    assert_eq!((int4.0, int4.1, int4.2), (34, 35, 715_827_876));
    let wide = so(&|sc| {
        packed::<i64>(
            &s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, EVERY_ROW, sc,
        )
        .unwrap()
    });
    assert_eq!(wide.2, 664_140_700);
    let got = so(&|sc| {
        super::blast_align_packed_nucl_scalar(
            &s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, sc,
        )
    });
    assert_eq!(got, int4, "score-only scalar port");
    let got = so(&|sc| {
        super::blast_align_packed_nucl_with_scratch(
            &s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, sc,
        )
    });
    assert_eq!(got, int4, "score-only dispatch");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:58,423-429,476-489,559-628
// No NCBI counterpart: on random problems with gap costs between 2^30 and 2^31 and scores in the
// hundreds of thousands and beyond (3/-4 and 3/-2 times 100000 to 35791394, the smallest gap costs
// of their tables or more), with the search's X-drop and with larger ones, each scalar port gives
// the `Int4` instance's results (NCBI's code, which a debug build would stop at an overflow) where
// NCBI's run is defined (`Int4Checked`), and the 64-bit instance's where it is not; some of them
// differ between the two instances (cells, scores or scripts that NCBI's `MININT` decides).
#[test]
fn band_gap_costs_give_ncbis_int4_results() {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, EVERY_ROW,
    };
    let mut state = 0x6C07_8965u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let (mut defined, mut undefined, mut differ) = (0usize, 0usize, 0usize);
    for case in 0..240 {
        let unit = [100_000, 300_000, 3_000_000, 35_791_394][case % 4];
        // (reward, penalty, gap_open_max, gap_extend_max) of the table, times `unit`
        let (r, p, gom, gem) = [(3, -4, 6, 3), (3, -2, 5, 5)][(case / 4) % 2];
        let (reward, penalty) = (r * unit, p * unit);
        let ge = (gem + next(2) as i32) * unit;
        // goe = 2^30 - d with d below the reward where it can be, so that NCBI's MININT plus a
        // match can pass the X-drop test
        let d_min = ge / 2 + 1;
        let d = d_min + next((reward - d_min).max(1) as u32) as i32;
        let goe = (1 << 30) - d;
        let go = goe - ge;
        if go < gom * unit {
            continue;
        }
        assert!(gap_bound_sum(go, ge) > 1 << 30);
        let x = if case % 3 == 0 {
            0
        } else {
            goe + next(2 * reward as u32) as i32
        };
        let matrix = super::build_blastna_matrix(reward, penalty);
        let (q, s, ps, qs, ss) = port_problem(&mut next);
        let what = format!("case {case} {reward}/{penalty} {go}/{ge} x {x}");

        let rows = |sc: &GapAlignScratch| -> Vec<usize> {
            sc.trace_rows[..sc.trace_rows_used]
                .iter()
                .map(Vec::len)
                .collect()
        };
        // the forward half from the seed, and from one subject letter past it (the first letters
        // off the seed's diagonal)
        for start in [ss, ss + 1] {
            let (qa, sa) = (&q[qs..], &s[start..]);
            let mut sc = GapAlignScratch::new();
            let (checked, ok) = ncbi_run(|| {
                forward::<Int4Checked>(
                    qa, sa, reward, penalty, &matrix, go, ge, x, EVERY_ROW, &mut sc,
                )
            });
            let checked = (checked, rows(&sc));
            let mut sc = GapAlignScratch::new();
            let got = super::extend_gapped_one_direction_with_traceback_scalar(
                qa, sa, reward, penalty, &matrix, go, ge, x, &mut sc,
            );
            let got = (got, rows(&sc));
            let mut sc = GapAlignScratch::new();
            let wide = forward::<i64>(
                qa, sa, reward, penalty, &matrix, go, ge, x, EVERY_ROW, &mut sc,
            );
            let wide = (wide.unwrap(), rows(&sc));
            if ok {
                defined += 1;
                let mut sc = GapAlignScratch::new();
                let int4 = forward::<i32>(
                    qa, sa, reward, penalty, &matrix, go, ge, x, EVERY_ROW, &mut sc,
                );
                let int4 = (int4.unwrap(), rows(&sc));
                assert_eq!(
                    (checked.0.as_ref().ok(), &checked.1),
                    (Some(&int4.0), &int4.1),
                    "{what} start {start}: NCBI's values (Int4Checked)"
                );
                assert_eq!(got, int4, "{what} start {start}: forward traceback");
                differ += usize::from(wide != int4);
            } else {
                undefined += 1;
                assert_eq!(
                    got, wide,
                    "{what} start {start}: forward traceback past Int4"
                );
            }
        }

        for (query_len, subject_len, query_offset, rev, byte_offset) in packed_calls(&q, &s, qs, ss)
        {
            let mut sc = GapAlignScratch::new();
            let (_, ok) = ncbi_run(|| {
                packed::<Int4Checked>(
                    &q,
                    &ps,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    go,
                    ge,
                    x,
                    rev,
                    byte_offset,
                    EVERY_ROW,
                    &mut sc,
                )
            });
            let mut sc = GapAlignScratch::new();
            let got = super::blast_align_packed_nucl_scalar(
                &q,
                &ps,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                go,
                ge,
                x,
                rev,
                byte_offset,
                &mut sc,
            );
            let mut sc = GapAlignScratch::new();
            let want = if ok {
                packed::<i32>(
                    &q,
                    &ps,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    go,
                    ge,
                    x,
                    rev,
                    byte_offset,
                    EVERY_ROW,
                    &mut sc,
                )
            } else {
                packed::<i64>(
                    &q,
                    &ps,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    go,
                    ge,
                    x,
                    rev,
                    byte_offset,
                    EVERY_ROW,
                    &mut sc,
                )
            };
            assert_eq!(Ok(got), want, "{what} reverse {rev}: score only");
        }
    }
    assert!(
        defined > 60 && undefined > 10,
        "defined {defined}, undefined {undefined}"
    );
    assert!(
        differ > 0,
        "no problem where NCBI's MININT decides ({defined} defined)"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-726
// No NCBI counterpart: where NCBI's values leave `Int4` (1073741823/1073741824 and 500000000/
// 500000000 from the first rows on) or NCBI's traceback walk steps below column 0 (its indices go
// negative and it reads outside its rows; scores 3/-4 times 35791394, gap costs 867793285/
// 107374182, X-drop 1117145767, line RG-XT's model of ALIGN_EX), the `Int4Checked` run is
// undefined and the scalar port gives the 64-bit instance's results, with no panic.
#[test]
fn undefined_ncbi_runs_take_the_64_bit_loops() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, EVERY_ROW,
    };
    let matrix = super::build_blastna_matrix(2, -3);
    let q = nt_codes("ACGTTGCAACGGTACCATGACGTTAGCATGCAAGTC");
    for (go, ge, defined) in [
        (100_000_000, 100_000_000, true),
        (1_073_741_823, 1_073_741_824, false),
        (500_000_000, 500_000_000, false),
    ] {
        let mut sc = GapAlignScratch::new();
        let (_, ok) = ncbi_run(|| {
            forward::<Int4Checked>(&q, &q, 2, -3, &matrix, go, ge, 30, EVERY_ROW, &mut sc)
        });
        assert_eq!(ok, defined, "gap costs {go}/{ge}");
    }

    let (reward, penalty) = (107_374_182, -143_165_576);
    let (go, ge, x) = (867_793_285, 107_374_182, 1_117_145_767);
    let matrix = super::build_blastna_matrix(reward, penalty);
    let q = nt_codes("AACCCACCCCCACCACCACCCAACACCCACCAAAA");
    let s = nt_codes("CCCCCACAACCCCCCAAAACAACAACACCAAAAA");
    let mut sc = GapAlignScratch::new();
    let (_, ok) = ncbi_run(|| {
        forward::<Int4Checked>(
            &q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, &mut sc,
        )
    });
    assert!(!ok, "NCBI's walk leaves its rows");
    let mut sc = GapAlignScratch::new();
    let want = forward::<i64>(
        &q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, &mut sc,
    )
    .unwrap();
    assert_eq!((want.0, want.1, want.2), (7, 7, 250_539_758));
    let mut sc = GapAlignScratch::new();
    let got = super::extend_gapped_one_direction_with_traceback_scalar(
        &q, &s, reward, penalty, &matrix, go, ge, x, &mut sc,
    );
    assert_eq!(got, want);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:531-533,656-669,689-726
// No NCBI counterpart: NCBI's row `a >= 1` counts `K + 1` bytes of its state array and writes the
// first `K`; a walk that steps up into row `a` at column `orig_b_index + K` reads a byte that
// NCBI's loops did not write in this extension, with every sum in `Int4` (`gap_trace_script`).
// Scores 3/-4 times 35791394, gap costs 882618783/107374182, X-drop 1109132398 (line RG-XT's
// model of ALIGN_EX, 2026-12-23): the best path climbs from a cell kept on NCBI's `MININT` beside
// the end of the band, and the walk steps up from it into row 3 at column 4, that row's `K`. The
// `Int4` instance, which reads LOSAT's own fill there, ends at (17, 16) with 214748360; the
// `Int4Checked` run is undefined, and each scalar port and kernel dispatch gives the alignment of
// the 64-bit loops, 71582788 at (10, 10). The same as the reverse half of the reversed problem.
#[test]
fn walks_into_a_rows_unwritten_byte_take_the_64_bit_loops() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward,
        extend_gapped_reverse_with_traceback_scalar_as as reverse_half, GapAlignScratch,
        Int4Checked, EVERY_ROW,
    };
    let (reward, penalty) = (107_374_182, -143_165_576);
    let (go, ge, x) = (882_618_783, 107_374_182, 1_109_132_398);
    assert!(gap_bound_sum(go, ge) > 1 << 30);
    assert!(gap_bound_sum(go, ge) <= i64::from(i32::MAX));
    let matrix = super::build_blastna_matrix(reward, penalty);
    let q = nt_codes("AACCCCCCCCCACAAACC");
    let s = nt_codes("CCAACCCCCCACAAACACC");
    let ends = |out: &TracebackOut| (out.0, out.1, out.2);
    let run = |f: &dyn Fn(&mut GapAlignScratch) -> TracebackOut| f(&mut GapAlignScratch::new());

    // forward half
    let int4 = run(&|sc| {
        forward::<i32>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!(ends(&int4), (17, 16, 214_748_360));
    let (_, defined) = ncbi_run(|| {
        let sc = &mut GapAlignScratch::new();
        forward::<Int4Checked>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc)
    });
    assert!(!defined, "NCBI's walk reads the byte K of row 3");
    let want = run(&|sc| {
        forward::<i64>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!(ends(&want), (10, 10, 71_582_788));
    let got = run(&|sc| {
        super::extend_gapped_one_direction_with_traceback_scalar(
            &q, &s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, want, "forward scalar port");
    let got = run(&|sc| {
        super::extend_gapped_one_direction_with_traceback_with_scratch(
            &q, &s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, want, "forward dispatch");

    // reverse half of the reversed problem
    let (qr, sr): (Vec<u8>, Vec<u8>) = (
        q.iter().rev().copied().collect(),
        s.iter().rev().copied().collect(),
    );
    let (n1, n2) = (q.len(), s.len());
    let (_, defined) = ncbi_run(|| {
        let sc = &mut GapAlignScratch::new();
        reverse_half::<Int4Checked>(&qr, &sr, n1, n2, &matrix, go, ge, x, EVERY_ROW, sc)
    });
    assert!(!defined, "reverse: NCBI's walk reads the byte K of row 3");
    let want = run(&|sc| {
        reverse_half::<i64>(&qr, &sr, n1, n2, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!(ends(&want), (10, 10, 71_582_788));
    let got = run(&|sc| {
        super::extend_gapped_reverse_with_traceback_scalar(&qr, &sr, n1, n2, &matrix, go, ge, x, sc)
    });
    assert_eq!(got, want, "reverse scalar port");
    let got = run(&|sc| {
        super::extend_gapped_one_direction_with_traceback_ex_with_scratch(
            &qr, &sr, n1, n2, reward, penalty, &matrix, go, ge, x, true, sc,
        )
    });
    assert_eq!(got, want, "reverse dispatch");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:58,601-606,3146-3172
// No NCBI counterpart: an X-drop past 2^30 at gap costs under the gap-cost bound
// (350000000/10000000, 2/-3, X-drop 2^30 + 10^6; the X-drop clamp keeps it, the problems being far
// smaller than the gap costs) lets NCBI's `MININT` plus a match pass the X-drop test, so NCBI keeps
// cells that the vector kernels' minus infinity drops: the 32-bit lanes decline it
// (`xdrop_align_past16`), the scalar port runs the `Int4` instance with its walk checked
// (`dp_fits_int4`: the X-drop stays 3.7 x 10^8 and more below 2^31; it had run `Int4Checked`), and
// the dispatch gives NCBI's cells and results, those of the `Int4` instance, with no other
// instance's cells (NCBI's run is defined in every one of these problems: line RG-XT's model of
// the test, 12 of 12).
#[test]
fn x_drops_where_mininit_passes_skip_the_vector_kernels() {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        MatrixBounds, EVERY_ROW,
    };
    let matrix = super::build_blastna_matrix(2, -3);
    let (go, ge, x) = (350_000_000, 10_000_000, (1 << 30) + 1_000_000);
    assert!(gap_bound_sum(go, ge) <= 1 << 30);
    assert!(
        super::dp_fits_int4(go, ge, x, MatrixBounds::of(&matrix), 300, 300, [&[], &[]])
            .is_some_and(|r| r.walk_checked)
    );
    let alone = |sc: &GapAlignScratch| sc.dp_mem_checked.is_empty() && sc.dp_mem_wide.is_empty();
    let mut state = 0x1F12_3BB5u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let mut differ = 0usize;
    for case in 0..12 {
        let (q, s, ps, qs, ss) = port_problem(&mut next);
        for (query_len, subject_len, query_offset, rev, byte_offset) in packed_calls(&q, &s, qs, ss)
        {
            let mut sc_got = GapAlignScratch::new();
            let got = super::blast_align_packed_nucl_with_scratch(
                &q,
                &ps,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                go,
                ge,
                x,
                rev,
                byte_offset,
                &mut sc_got,
            );
            let mut sc = GapAlignScratch::new();
            let int4 = packed::<i32>(
                &q,
                &ps,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                go,
                ge,
                x,
                rev,
                byte_offset,
                EVERY_ROW,
                &mut sc,
            )
            .unwrap();
            let mut sc = GapAlignScratch::new();
            let wide = packed::<i64>(
                &q,
                &ps,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                go,
                ge,
                x,
                rev,
                byte_offset,
                EVERY_ROW,
                &mut sc,
            )
            .unwrap();
            assert_eq!(got, int4, "case {case} reverse {rev}: score only");
            assert!(
                alone(&sc_got),
                "case {case} reverse {rev}: score only on the Int4 instance"
            );
            differ += usize::from(wide.3 != int4.3);
        }
        let mut sc_got = GapAlignScratch::new();
        let got = super::extend_gapped_one_direction_with_traceback_with_scratch(
            &q[qs..],
            &s[ss..],
            2,
            -3,
            &matrix,
            go,
            ge,
            x,
            &mut sc_got,
        );
        let mut sc = GapAlignScratch::new();
        let int4 = forward::<i32>(
            &q[qs..],
            &s[ss..],
            2,
            -3,
            &matrix,
            go,
            ge,
            x,
            EVERY_ROW,
            &mut sc,
        );
        let int4 = int4.unwrap();
        assert_eq!(got, int4, "case {case}: traceback");
        assert!(
            alone(&sc_got),
            "case {case}: traceback on the Int4 instance"
        );
    }
    assert!(differ > 0, "NCBI's MININT kept no cell");
}

/// The three scalar ports and their dispatches on one problem under the gap-cost bound whose X-drop
/// lets NCBI's `MININT` pass (scores 3/-4 times 35791394, so the vector kernels decline every
/// call): the traceback halves (forward on `q` and `s`, the reverse half on the reversed sequences,
/// the same problem) run on `scratch()` and give `want`, the 64-bit instance's result on a fresh
/// scratch, whose ends are `ends`; the score-only call on the packed subject (rows `q`, columns
/// `s`) gives `want_score_only` (`None`: the 64-bit instance's). The `Int4Checked` runs of the
/// tracebacks are undefined; `score_only_defined` says whether the score-only one is. `int4` says
/// whether the `Int4` instance runs the calls (`dp_fits_int4`: the X-drop stays `max(goe +
/// gap_extend, -low)` below 2^31), its walk checked: its traceback runs then end at the walk
/// (`Stop::Undefined`) and the 64-bit loops run with no `Int4Checked` run, and the score-only call
/// keeps the `Int4` instance's run; otherwise `Int4Checked` runs first.
#[allow(clippy::too_many_arguments)]
fn under_bound_ports_give(
    q: &[u8],
    s: &[u8],
    (go, ge, x): (i32, i32, i32),
    scratch: &dyn Fn() -> super::GapAlignScratch,
    ends: (usize, usize, i32),
    score_only_defined: bool,
    want_score_only: Option<(usize, usize, i32)>,
    int4: bool,
) {
    use super::{
        blast_align_packed_nucl_scalar_as as packed, dp_fits_int4,
        extend_gapped_one_direction_with_traceback_scalar_as as forward,
        extend_gapped_reverse_with_traceback_scalar_as as reverse_half, GapAlignScratch,
        Int4Checked, MatrixBounds, EVERY_ROW,
    };
    let (reward, penalty) = (107_374_182, -143_165_576);
    let matrix = super::build_blastna_matrix(reward, penalty);
    assert!(gap_bound_sum(go, ge) <= 1 << 30);
    let fresh = |f: &dyn Fn(&mut GapAlignScratch) -> TracebackOut| f(&mut GapAlignScratch::new());
    let out_ends = |out: &TracebackOut| (out.0, out.1, out.2);
    let reach = dp_fits_int4(
        go,
        ge,
        x,
        MatrixBounds::of(&matrix),
        q.len(),
        s.len(),
        [q, s],
    );
    assert_eq!(
        reach.map(|r| r.walk_checked),
        int4.then_some(true),
        "the Int4 instance runs these calls with its walk checked: {int4}"
    );
    // a traceback port's call on `scratch()`: its result, and the cells of the instances that ran
    let on = |f: &dyn Fn(&mut GapAlignScratch) -> TracebackOut| {
        let mut sc = scratch();
        let out = f(&mut sc);
        let (checked, wide) = (!sc.dp_mem_checked.is_empty(), !sc.dp_mem_wide.is_empty());
        assert!(wide, "the 64-bit loops ran");
        assert_eq!(checked, !int4, "Int4Checked ran: {}", !int4);
        out
    };

    // forward half
    let (_, defined) = ncbi_run(|| {
        let sc = &mut scratch();
        forward::<Int4Checked>(q, s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc)
    });
    assert!(!defined, "forward: NCBI's run is undefined");
    let want = fresh(&|sc| {
        forward::<i64>(q, s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!(out_ends(&want), ends, "forward: the 64-bit loops");
    let got = on(&|sc| {
        super::extend_gapped_one_direction_with_traceback_scalar(
            q, s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, want, "forward scalar port");
    let got = on(&|sc| {
        super::extend_gapped_one_direction_with_traceback_with_scratch(
            q, s, reward, penalty, &matrix, go, ge, x, sc,
        )
    });
    assert_eq!(got, want, "forward dispatch");

    // reverse half of the reversed problem
    let (qr, sr): (Vec<u8>, Vec<u8>) = (
        q.iter().rev().copied().collect(),
        s.iter().rev().copied().collect(),
    );
    let (n1, n2) = (q.len(), s.len());
    let (_, defined) = ncbi_run(|| {
        let sc = &mut scratch();
        reverse_half::<Int4Checked>(&qr, &sr, n1, n2, &matrix, go, ge, x, EVERY_ROW, sc)
    });
    assert!(!defined, "reverse: NCBI's run is undefined");
    let want = fresh(&|sc| {
        reverse_half::<i64>(&qr, &sr, n1, n2, &matrix, go, ge, x, EVERY_ROW, sc).unwrap()
    });
    assert_eq!(out_ends(&want), ends, "reverse: the 64-bit loops");
    let got = on(&|sc| {
        super::extend_gapped_reverse_with_traceback_scalar(&qr, &sr, n1, n2, &matrix, go, ge, x, sc)
    });
    assert_eq!(got, want, "reverse scalar port");
    let got = on(&|sc| {
        super::extend_gapped_one_direction_with_traceback_ex_with_scratch(
            &qr, &sr, n1, n2, reward, penalty, &matrix, go, ge, x, true, sc,
        )
    });
    assert_eq!(got, want, "reverse dispatch");

    // score only, packed subject (rows: the subject, here `q`)
    let pq = nt_packed(q);
    let so = |f: &dyn Fn(&mut GapAlignScratch) -> (usize, usize, i32, usize)| {
        f(&mut GapAlignScratch::new())
    };
    let (checked, defined) = ncbi_run(|| {
        let sc = &mut GapAlignScratch::new();
        packed::<Int4Checked>(
            s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, EVERY_ROW, sc,
        )
    });
    assert_eq!(defined, score_only_defined, "score only: NCBI's run");
    let want = if defined {
        checked.unwrap()
    } else {
        so(&|sc| {
            packed::<i64>(
                s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, EVERY_ROW, sc,
            )
            .unwrap()
        })
    };
    let (b_end, a_end, score) = (want.0, want.1, want.2);
    assert_eq!(
        (a_end, b_end, score),
        want_score_only.unwrap_or(ends),
        "score only"
    );
    for dispatch in [false, true] {
        let port = if dispatch {
            super::blast_align_packed_nucl_with_scratch
        } else {
            super::blast_align_packed_nucl_scalar
        };
        let what = ["score-only scalar port", "score-only dispatch"][usize::from(dispatch)];
        let mut sc = GapAlignScratch::new();
        let got = port(s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, &mut sc);
        assert_eq!(got, want, "{what}");
        if int4 {
            let alone = sc.dp_mem_checked.is_empty() && sc.dp_mem_wide.is_empty();
            assert!(alone, "{what}: the Int4 instance alone");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:58,531-533,601-606
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:666-669,689-726
// PD-LOSAT-NCBI-DEFECTS exception #2251, the Owner's Q-IMX-TB=A (2026-12-24): under the gap-cost
// bound, an X-drop of 2^30 plus the best score or more lets NCBI's `MININT` cells pass its X-drop
// test, and its traceback walk can then read a byte that its loops did not write. Scores 3/-4 times
// 35791394 (line RG-XT's model of ALIGN_EX, 2026-12-24): at 83770756/286331152 with X-drop
// 1304984603 the walk reads row 1's last byte, which NCBI counts and does not write, and at
// 124280864/250539758 with X-drop 1572620430 it steps below column 0. Dev's `Int4` instance wrote,
// without a word, an alignment of its own fill or of its saturated steps there (214748360 at
// (14, 18) and at (16, 12)); the scalar ports and the dispatches now take the 64-bit loops'
// alignments (190372428 at (14, 18) and 162050288 at (16, 12)). The score-only calls of the same
// problems read no script: their runs are NCBI's, `MININT`-kept cells included.
#[test]
fn x_drops_past_mininit_under_the_bound_take_the_64_bit_loops() {
    use super::{extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch};
    let (reward, penalty) = (107_374_182, -143_165_576);
    let matrix = super::build_blastna_matrix(reward, penalty);
    for (q, s, costs, int4_ends, ends, int4) in [
        (
            "CACCCACAAACCCC",
            "AAACAACCCACAAACCCCC",
            (83_770_756, 286_331_152, 1_304_984_603),
            (14, 18, 214_748_360),
            (14, 18, 190_372_428),
            true,
        ),
        (
            "AAGCATTGGAAAAATA",
            "ATTGGAAAAATA",
            (124_280_864, 250_539_758, 1_572_620_430),
            (16, 12, 214_748_360),
            (16, 12, 162_050_288),
            false,
        ),
    ] {
        let (q, s) = (nt_codes(q), nt_codes(s));
        let (go, ge, x) = costs;
        let dev = forward::<i32>(
            &q,
            &s,
            reward,
            penalty,
            &matrix,
            go,
            ge,
            x,
            super::EVERY_ROW,
            &mut GapAlignScratch::new(),
        )
        .unwrap();
        assert_eq!((dev.0, dev.1, dev.2), int4_ends, "dev's Int4 instance");
        under_bound_ports_give(
            &q,
            &s,
            costs,
            &GapAlignScratch::new,
            ends,
            true,
            Some(int4_ends),
            int4,
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:689-726
// The same exception and answer: here (288986857/107374182, X-drop 1496918023) NCBI's walk steps
// below column 0, and in dev's `Int4` instance, whose step there keeps column 0, a gap in column 0
// whose byte keeps the extend flag never ended (line RG-XT's model; a debug build would stop when
// the gap's count passes `u32`). The scalar ports and the dispatches give the 64-bit loops'
// alignment, 104718477 at (22, 14), at once (each run in a thread of its own, so that a walk
// without end fails the test).
#[test]
fn walks_without_an_end_under_the_bound_take_the_64_bit_loops() {
    let (q, s) = (
        nt_codes("GCCCACGGGCGACAAAAGAGAG"),
        nt_codes("CCGACAAAAGAGAGC"),
    );
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        under_bound_ports_give(
            &q,
            &s,
            (288_986_857, 107_374_182, 1_496_918_023),
            &super::GapAlignScratch::new,
            (22, 14, 104_718_477),
            true,
            Some((22, 14, 214_748_360)),
            true,
        );
        let _ = tx.send(());
    });
    match rx.recv_timeout(std::time::Duration::from_secs(60)) {
        Ok(()) => {}
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("a walk did not end in 60 s"),
        Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => panic!("the ports' checks failed"),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:601-628
// The same exception: under the gap-cost bound an X-drop near 2^31 takes NCBI's sums past `Int4`
// (here, at 25108096/322122546 with X-drop 1721391667, `score_gap_col - gap_extend` leaves it: line
// RG-XT's model), where dev's `Int4` instance stopped a debug build at the overflow and wrapped in
// a release build. The three scalar ports and their dispatches give the 64-bit loops' results
// (107374182 at (1, 1)).
#[test]
fn sums_past_int4_under_the_bound_take_the_64_bit_loops() {
    let (q, s) = (nt_codes("CACACA"), nt_codes("CCAAC"));
    under_bound_ports_give(
        &q,
        &s,
        (25_108_096, 322_122_546, 1_721_391_667),
        &super::GapAlignScratch::new,
        (1, 1, 107_374_182),
        false,
        None,
        false,
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:128-139,666-669,689-726
// The same exception and answer: a scratch whose traceback rows hold the bytes of earlier
// extensions (`s_GapPurgeState` keeps them, as `gap_alloc_trace_row` does), here `SCRIPT_SUB` in
// every byte, and a walk that reads row 2's last byte (32948627/286331152, X-drop 1243772650):
// dev's `Int4` instance read that byte, stepped by it out of row 1 and panicked; the scalar ports
// and the dispatches give the 64-bit loops' alignment, 181799737 at (15, 19), as on a fresh
// scratch.
#[test]
fn reused_rows_under_the_bound_take_the_64_bit_loops() {
    use super::{extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch};
    let (q, s) = (
        nt_codes("ACAAAAACAACCCACAA"),
        nt_codes("CCCCACAAAAACAACCCAC"),
    );
    let (go, ge, x) = (32_948_627, 286_331_152, 1_243_772_650);
    let reused = || {
        let mut sc = GapAlignScratch::new();
        sc.trace_rows = vec![vec![super::SCRIPT_SUB; 64]; 40];
        sc
    };
    let (reward, penalty) = (107_374_182, -143_165_576);
    let matrix = super::build_blastna_matrix(reward, penalty);
    let int4 = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let sc = &mut reused();
        forward::<i32>(
            &q,
            &s,
            reward,
            penalty,
            &matrix,
            go,
            ge,
            x,
            super::EVERY_ROW,
            sc,
        )
    }));
    assert!(
        int4.is_err(),
        "dev's Int4 instance stops at a read outside its rows"
    );
    under_bound_ports_give(
        &q,
        &s,
        (go, ge, x),
        &reused,
        (15, 19, 181_799_737),
        true,
        Some((15, 19, 214_748_360)),
        true,
    );
}

/// How the calls of `reach_ports_give` run (`DpScore::rows_in_reach`, `DpScore::below_best`,
/// `dp_wide`).
#[derive(Clone, Copy)]
enum Route {
    /// Wholly on the `Int4` instance: the result of the `Int4` instance with every row
    /// (`EVERY_ROW`), the scratch's checked and 64-bit cells unused.
    Whole,
    /// On the `Int4` instance up to the end of its reach (`Stop::Reach`), then on `Int4Checked`
    /// from the rows where it stopped: the result of the `Int4` instance with every row, which is
    /// that of `Int4Checked` from the start (NCBI's run is defined), the 64-bit cells unused, and
    /// in the checked cells no cell of row 0 (cell 1, left of the band where the `Int4` rows
    /// stopped, still holds `MININT`).
    Resumed,
    /// On the `Int4` instance until NCBI's X-drop difference leaves `Int4` (`Stop::Undefined`),
    /// then on the 64-bit loops from the start: their result (NCBI's run is undefined, and the
    /// `Int4` instance with every row ends at the wrap too, where dev's wrapped in a release build
    /// and went on), the checked cells unused (no `Int4Checked` run).
    Wrapped,
    /// On `Int4Checked` from the start (`dp_fits_int4` gives `None`) until a sum leaves `Int4`,
    /// then on the 64-bit loops from the start: their result (NCBI's run is undefined), both
    /// instances' cells used.
    Checked,
    /// On `Int4Checked` from the start (`dp_fits_int4` gives `None`), its result kept: NCBI's run
    /// is defined, and its result is that of the `Int4` instance with every row, the 64-bit cells
    /// unused.
    Kept,
}

/// The three scalar ports and their dispatches from the origin of `q` (rows; the packed subject of
/// the score-only call) and `s` (columns), at `scores` and `costs` (gap open, gap extend, X-drop),
/// each call on a fresh scratch: the result and the cells that `route` names. Of a dispatch that the
/// vector kernels answered, the result alone.
fn reach_ports_give(
    q: &[u8],
    s: &[u8],
    (reward, penalty): (i32, i32),
    (go, ge, x): (i32, i32, i32),
    route: Route,
) {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward,
        extend_gapped_reverse_with_traceback_scalar_as as reverse_half, GapAlignScratch,
        Int4Checked, Stop, EVERY_ROW, GAP_MININT,
    };
    let matrix = super::build_blastna_matrix(reward, penalty);
    let (n1, n2) = (q.len(), s.len());
    let (qr, sr): (Vec<u8>, Vec<u8>) = (
        q.iter().rev().copied().collect(),
        s.iter().rev().copied().collect(),
    );
    let pq = nt_packed(q);
    let fresh = GapAlignScratch::new;
    // the scratch after a port's call: the cells of the instances that ran
    let cells = |sc: &GapAlignScratch, what: &str| {
        // only a scalar port asks for the matrix's bounds (`XMatrix::bounds`)
        if sc.x_matrix.as_ref().is_some_and(|m| m.bounds.is_none()) {
            assert!(what.ends_with("dispatch"), "{what}: a scalar port ran");
            return;
        }
        let (checked, wide) = (!sc.dp_mem_checked.is_empty(), !sc.dp_mem_wide.is_empty());
        match route {
            Route::Whole => assert!(!checked && !wide, "{what}: the Int4 instance alone"),
            Route::Resumed => {
                assert!(checked && !wide, "{what}: Int4Checked after the Int4 rows");
                assert!(
                    sc.dp_mem_checked[1].best.0 == GAP_MININT,
                    "{what}: Int4Checked went on from the Int4 rows, not from row 0"
                );
            }
            Route::Wrapped => assert!(!checked && wide, "{what}: the 64-bit loops alone"),
            Route::Checked => assert!(
                checked && wide,
                "{what}: Int4Checked, then the 64-bit loops"
            ),
            Route::Kept => assert!(checked && !wide, "{what}: Int4Checked alone"),
        }
    };
    // what the ports must give: the `Int4` instance with every row, or the 64-bit loops
    fn want<T: PartialEq + std::fmt::Debug>(
        route: Route,
        narrow: impl FnOnce() -> Result<T, Stop>,
        checked: impl FnOnce() -> Result<T, Stop>,
        wide: impl FnOnce() -> Result<T, Stop>,
    ) -> T {
        match route {
            Route::Whole => narrow().expect("the Int4 instance with every row gives a result"),
            Route::Resumed | Route::Kept => {
                let (ncbi, defined) = ncbi_run(checked);
                assert!(defined, "NCBI's run is defined");
                let r = narrow().expect("the Int4 instance with every row gives a result");
                assert_eq!(ncbi.as_ref().ok(), Some(&r), "Int4Checked from the start");
                r
            }
            Route::Wrapped => {
                let (_, defined) = ncbi_run(checked);
                assert!(!defined, "NCBI's run is undefined");
                assert_eq!(
                    narrow().err(),
                    Some(Stop::Undefined),
                    "the Int4 instance with every row"
                );
                wide().expect("the 64-bit loops give a result")
            }
            Route::Checked => {
                let (_, defined) = ncbi_run(checked);
                assert!(!defined, "NCBI's run is undefined");
                wide().expect("the 64-bit loops give a result")
            }
        }
    }

    // forward half
    let want_forward = want(
        route,
        || {
            forward::<i32>(
                q,
                s,
                reward,
                penalty,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            forward::<Int4Checked>(
                q,
                s,
                reward,
                penalty,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            forward::<i64>(
                q,
                s,
                reward,
                penalty,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
    );
    for dispatch in [false, true] {
        let port = if dispatch {
            super::extend_gapped_one_direction_with_traceback_with_scratch
        } else {
            super::extend_gapped_one_direction_with_traceback_scalar
        };
        let what = ["forward scalar port", "forward dispatch"][usize::from(dispatch)];
        let mut sc = fresh();
        let got = port(q, s, reward, penalty, &matrix, go, ge, x, &mut sc);
        assert_eq!(got, want_forward, "{what}");
        cells(&sc, what);
    }

    // reverse half of the reversed problem
    let want_reverse = want(
        route,
        || {
            reverse_half::<i32>(
                &qr,
                &sr,
                n1,
                n2,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            reverse_half::<Int4Checked>(
                &qr,
                &sr,
                n1,
                n2,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            reverse_half::<i64>(
                &qr,
                &sr,
                n1,
                n2,
                &matrix,
                go,
                ge,
                x,
                EVERY_ROW,
                &mut fresh(),
            )
        },
    );
    let mut sc = fresh();
    let got = super::extend_gapped_reverse_with_traceback_scalar(
        &qr, &sr, n1, n2, &matrix, go, ge, x, &mut sc,
    );
    assert_eq!(got, want_reverse, "reverse scalar port");
    cells(&sc, "reverse scalar port");
    let mut sc = fresh();
    let got = super::extend_gapped_one_direction_with_traceback_ex_with_scratch(
        &qr, &sr, n1, n2, reward, penalty, &matrix, go, ge, x, true, &mut sc,
    );
    assert_eq!(got, want_reverse, "reverse dispatch");
    cells(&sc, "reverse dispatch");

    // score only, packed subject (rows: the subject, here `q`)
    let want_score_only = want(
        route,
        || {
            packed::<i32>(
                s,
                &pq,
                n2,
                n1,
                -1,
                &matrix,
                go,
                ge,
                x,
                false,
                -1,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            packed::<Int4Checked>(
                s,
                &pq,
                n2,
                n1,
                -1,
                &matrix,
                go,
                ge,
                x,
                false,
                -1,
                EVERY_ROW,
                &mut fresh(),
            )
        },
        || {
            packed::<i64>(
                s,
                &pq,
                n2,
                n1,
                -1,
                &matrix,
                go,
                ge,
                x,
                false,
                -1,
                EVERY_ROW,
                &mut fresh(),
            )
        },
    );
    for dispatch in [false, true] {
        let port = if dispatch {
            super::blast_align_packed_nucl_with_scratch
        } else {
            super::blast_align_packed_nucl_scalar
        };
        let what = ["score-only scalar port", "score-only dispatch"][usize::from(dispatch)];
        let mut sc = fresh();
        let got = port(s, &pq, n2, n1, -1, &matrix, go, ge, x, false, -1, &mut sc);
        assert_eq!(got, want_score_only, "{what}");
        cells(&sc, what);
    }
}

// No NCBI counterpart (reviews RV_IMX6 R6-1 and RV_IMX7 R7-1): with scores past the 16-bit lanes'
// `MAX_M` and the X-drops of a search, a scalar port keeps the `Int4` instance while its best
// score stays within `room` (2^31 - 1 less the largest score: `dp_fits_int4`), its rows in runs of
// at most `room / max_m + 1` where `max_m * min(m, n)` passes `room`: two unrelated random sequences
// of 40,000 letters at 30000/-30000 (gap costs 90000/60000, X-drop 2,000,000; every row at once), at
// 2^20/-2^20 (2,047 rows to a run from a best score of 0) a sequence of 3,000 letters and a copy with
// three of every eight letters changed, whose best score climbs a quarter of a match a row over two
// runs of rows, and two identical sequences of 1,100 letters, whose best score passes 2^30 (every
// row at once). A bound on the call's lengths had sent the first two to the checked loops (12 % to
// 37 % more instructions on searches of 300 kb at `-reward 30000`, line RG-XT's probe of
// 2026-12-24), and a reach of `2^31 - 1 - max(2^30, x + goe)`, which kept NCBI's X-drop difference
// in `Int4` by the bound alone, sent the third to them from its start (it fails on 22445956bf).
#[test]
fn long_calls_keep_the_int4_instance_while_their_best_score_stays_in_reach() {
    let mut state = 0x3C6E_F372u32;
    let mut base = move || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        ((state >> 16) & 3) as u8
    };
    let q: Vec<u8> = (0..40_000).map(|_| base()).collect();
    let s: Vec<u8> = (0..40_000).map(|_| base()).collect();
    reach_ports_give(
        &q,
        &s,
        (30_000, -30_000),
        (90_000, 60_000, 2_000_000),
        Route::Whole,
    );

    let unit = 1 << 20;
    let costs = (3 * unit, 2 * unit, 64 * unit);
    let q: Vec<u8> = (0..3_000).map(|_| base()).collect();
    let s: Vec<u8> = q
        .iter()
        .enumerate()
        .map(|(i, &c)| {
            if matches!(i % 8, 2 | 5 | 7) {
                (c + 1) & 3
            } else {
                c
            }
        })
        .collect();
    reach_ports_give(&q, &s, (unit, -unit), costs, Route::Whole);

    let q: Vec<u8> = (0..1_100).map(|_| base()).collect();
    reach_ports_give(&q, &q, (unit, -unit), costs, Route::Whole);
}

// No NCBI counterpart (review RV_IMX7 R7-1): a call whose best score passes `room` (2^31 - 1 less
// the largest score) goes on from the row where the `Int4` instance's rows stopped (`Stop::Reach`),
// on `Int4Checked` with those rows' cells copied (`GapAlignScratch::copy_int4_cells`), where a
// reach of `2^31 - 1 - max(2^30, x + goe)` had thrown the `Int4` rows away and run `Int4Checked`
// from row 1.
// Two sequences that share 2,047 random letters and then differ in each of 50 more, at 2^20/-2^20
// (gap costs 3, 2 and 64 times 2^20): the `Int4` rows stop after row 2,047, whose best score,
// 2047 x 2^20 = 2146435072, passes `room` (2146435071), and `Int4Checked` goes on from there to the
// end with no cell of row 0 in its cells: NCBI's run, defined, whose result is that of `Int4Checked`
// from the start and of dev's `Int4` instance (line RG-XT's model of the ports, 2026-12-25); each
// scalar port and dispatch gives it by the same route.
#[test]
fn int4_rows_past_their_reach_go_on_in_int4_checked() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, MatrixBounds, Rows, Stop, EVERY_ROW, GAP_MININT,
    };
    let mut state = 0x5851_F42Du32;
    let mut base = move || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        ((state >> 16) & 3) as u8
    };
    let shared: Vec<u8> = (0..2_047).map(|_| base()).collect();
    let tail: Vec<u8> = (0..50).map(|_| base()).collect();
    let q: Vec<u8> = shared.iter().chain(&tail).copied().collect();
    let s: Vec<u8> = shared
        .iter()
        .copied()
        .chain(tail.iter().map(|&c| (c + 1) & 3))
        .collect();
    let unit = 1 << 20;
    let (go, ge, x) = (3 * unit, 2 * unit, 64 * unit);
    let matrix = super::build_blastna_matrix(unit, -unit);
    let reach = super::dp_fits_int4(
        go,
        ge,
        x,
        MatrixBounds::of(&matrix),
        q.len(),
        s.len(),
        [&q[..], &s[..]],
    )
    .expect("the Int4 instance runs the call");
    assert_eq!(
        (reach.room, reach.rise),
        ((1 << 31) - 1 - i64::from(unit), i64::from(unit))
    );
    let run = |rows: Rows, sc: &mut GapAlignScratch| {
        forward::<Int4Checked>(&q, &s, unit, -unit, &matrix, go, ge, x, rows, sc)
    };

    let mut sc = GapAlignScratch::new();
    let int4 = forward::<i32>(
        &q,
        &s,
        unit,
        -unit,
        &matrix,
        go,
        ge,
        x,
        Rows { reach, from: None },
        &mut sc,
    );
    let done = match int4 {
        Err(Stop::Reach(done)) => done,
        other => panic!("the Int4 rows did not stop at their reach: {other:?}"),
    };
    assert_eq!((done.a_index, done.best_score), (2_047, 2_047 << 20));
    sc.copy_int4_cells(&done, s.len());
    let rows = Rows {
        reach: EVERY_ROW.reach,
        from: Some(done),
    };
    let (resumed, defined) = ncbi_run(|| run(rows, &mut sc));
    assert!(defined, "NCBI's run is defined");
    assert!(
        sc.dp_mem_checked[1].best.0 == GAP_MININT,
        "no cell of row 0 in Int4Checked's cells"
    );
    let (from_start, defined) = ncbi_run(|| run(EVERY_ROW, &mut GapAlignScratch::new()));
    assert!(defined, "NCBI's run from the start is defined");
    assert_eq!(resumed, from_start, "Int4Checked from the start");
    let dev = forward::<i32>(
        &q,
        &s,
        unit,
        -unit,
        &matrix,
        go,
        ge,
        x,
        EVERY_ROW,
        &mut GapAlignScratch::new(),
    )
    .unwrap();
    assert_eq!((dev.0, dev.1, dev.2), (2_047, 2_047, 2_146_435_072));
    assert_eq!(resumed.ok(), Some(dev), "dev's Int4 instance");
    reach_ports_give(&q, &s, (unit, -unit), (go, ge, x), Route::Resumed);
}

// No NCBI counterpart (review RV_IMX7 R7-1): the `Int4` instance forms NCBI's X-drop difference
// `best_score - score` in two's complement (`DpScore::below_best`), so that its reach needs no bound
// for it: where NCBI's difference leaves `Int4` (undefined in its C code; dev's instance stopped a
// debug build there and wrapped in a release build, as NCBI's binaries do) it wraps below 0 with a
// score not above the best score, and the run ends (`Stop::Undefined`) and takes the 64-bit loops
// from the start, where `Int4Checked` would see the same difference leave `Int4`. Scores
// 216143802/-603699596, gap costs 352156294/37892051 and X-drop 781454536, under every bound of
// `dp_fits_int4` (line RG-XT's model of the ports, 2026-12-25): in row 15 the cells left of the
// alignment are dropped one by one, and column 9, whose column gap was set in row 5
// (-749065935), lies 2237222122 below the best score 1488156187; the 64-bit loops give 1488156187
// at (14, 19).
#[test]
fn wrapped_x_drop_differences_take_the_64_bit_loops() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, MatrixBounds, Rows, Stop, EVERY_ROW,
    };
    use crate::common::GapEditOp::{Del, Ins, Sub};
    let (reward, penalty) = (216_143_802, -603_699_596);
    let (go, ge, x) = (352_156_294, 37_892_051, 781_454_536);
    let matrix = super::build_blastna_matrix(reward, penalty);
    let q = nt_codes("ACGAAACCCGGCAGAGG");
    let s = nt_codes("CGGGCAGCGAACCCGGCAGCGCCA");
    let reach = super::dp_fits_int4(
        go,
        ge,
        x,
        MatrixBounds::of(&matrix),
        q.len(),
        s.len(),
        [&q[..], &s[..]],
    )
    .expect("the Int4 instance runs the call");
    let int4 = forward::<i32>(
        &q,
        &s,
        reward,
        penalty,
        &matrix,
        go,
        ge,
        x,
        Rows { reach, from: None },
        &mut GapAlignScratch::new(),
    );
    assert_eq!(int4.err(), Some(Stop::Undefined), "the difference wraps");
    let (_, defined) = ncbi_run(|| {
        forward::<Int4Checked>(
            &q,
            &s,
            reward,
            penalty,
            &matrix,
            go,
            ge,
            x,
            EVERY_ROW,
            &mut GapAlignScratch::new(),
        )
    });
    assert!(!defined, "NCBI's run is undefined");
    let wide = forward::<i64>(
        &q,
        &s,
        reward,
        penalty,
        &matrix,
        go,
        ge,
        x,
        EVERY_ROW,
        &mut GapAlignScratch::new(),
    )
    .unwrap();
    assert_eq!((wide.0, wide.1, wide.2), (14, 19, 1_488_156_187));
    assert_eq!(
        wide.7,
        vec![Del(5), Sub(1), Del(1), Sub(2), Ins(1), Sub(10)]
    );
    reach_ports_give(&q, &s, (reward, penalty), (go, ge, x), Route::Wrapped);
}

// No NCBI counterpart (pull request #2251, p4ab row `pxd`): at X-drops where NCBI's `MININT` can pass
// its X-drop test but no sum of NCBI's loops can leave `Int4` (`dp_fits_int4`: the X-drop stays
// `max(goe + gap_extend, -low)` or more below 2^31), the scalar ports keep the `Int4` instance, its
// walk checked, as dev's ran them: row `pxd`'s scoring system (`-reward 30000 -penalty -30000
// -gapopen 90000 -gapextend 60000`) with its X-drops of 80000 bits (raw 1526195626, past 2^30 less
// the largest score), on 300 random letters and a copy with every seventh letter changed, the
// 101st dropped and an N in place of the 202nd, where the band covers every cell (line RG-XT's
// model of the ports, 2026-12-25: 300 x 299 letters, score 6195000). A bound of `x + max_m < 2^30`
// had sent every such call to `Int4Checked` (15 % to 19 % more instructions than dev on the row,
// the same output); NCBI's run is defined here, and `Int4Checked` gives the same result.
#[test]
fn x_drops_where_mininit_passes_keep_the_int4_instance() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, MatrixBounds, EVERY_ROW,
    };
    let mut state = 0x2F6B_E38Au32;
    let mut base = move || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        ((state >> 16) & 3) as u8
    };
    let q: Vec<u8> = (0..300).map(|_| base()).collect();
    let mut s: Vec<u8> = q
        .iter()
        .enumerate()
        .map(|(i, &c)| if i % 7 == 3 { (c + 1) & 3 } else { c })
        .collect();
    s.remove(100);
    s[200] = 14;
    let (reward, penalty) = (30_000, -30_000);
    let (go, ge, x) = (90_000, 60_000, 1_526_195_626);
    let matrix = super::build_blastna_matrix(reward, penalty);
    let bounds = MatrixBounds::of(&matrix);
    let reach = super::dp_fits_int4(go, ge, x, bounds, q.len(), s.len(), [&q[..], &s[..]])
        .expect("the Int4 instance runs the call");
    assert!(reach.walk_checked && reach.rise == 0);
    let (checked, defined) = ncbi_run(|| {
        let sc = &mut GapAlignScratch::new();
        forward::<Int4Checked>(&q, &s, reward, penalty, &matrix, go, ge, x, EVERY_ROW, sc)
    });
    assert!(defined, "NCBI's run is defined");
    let got = super::extend_gapped_one_direction_with_traceback_scalar(
        &q,
        &s,
        reward,
        penalty,
        &matrix,
        go,
        ge,
        x,
        &mut GapAlignScratch::new(),
    );
    assert_eq!((got.0, got.1, got.2), (300, 299, 6_195_000));
    assert_eq!(checked.ok(), Some(got), "Int4Checked");
    reach_ports_give(&q, &s, (reward, penalty), (go, ge, x), Route::Whole);
}

// No NCBI counterpart: a call that reads the gap letter (BLASTNA 15, whose scores are NCBI's
// `MININT`; a code past it counts the same) bounds its X-drop by `MININT` (`dp_fits_int4`: `x +
// 2^30 <= 2^31`), as a cell below `MININT`, which an X-drop past 2^30 can keep, plus that score
// leaves `Int4`. Scores 3/-4 times 35791394, gap costs 68042413/279898981, X-drop 1423609926, `q`
// CACA and `s` CACA and the gap letter (line RG-XT's model of the ports, 2026-12-25): NCBI's run
// forms -2261380161 at the gap letter's column (`Int4Checked` sees it), and each port gives the
// 64-bit loops' alignment, 429496728 at (4, 4), after `Int4Checked`; with T in the gap letter's
// place the call keeps the `Int4` instance, its walk checked, and gives the same alignment.
#[test]
fn calls_reading_the_gap_letter_bound_the_x_drop_by_its_mininit() {
    use super::{MatrixBounds, GAP_LETTER};
    let (reward, penalty) = (107_374_182, -143_165_576);
    let (go, ge, x) = (68_042_413, 279_898_981, 1_423_609_926);
    let bounds = MatrixBounds::of(&super::build_blastna_matrix(reward, penalty));
    let q = nt_codes("CACA");
    let gap = [nt_codes("CACA"), vec![GAP_LETTER]].concat();
    let t = nt_codes("CACAT");
    let fits = |s: &[u8]| {
        super::dp_fits_int4(go, ge, x, bounds, q.len(), s.len(), [&q[..], s])
            .map(|r| r.walk_checked)
    };
    assert_eq!(fits(&gap), None);
    assert_eq!(fits(&t), Some(true));
    reach_ports_give(&q, &gap, (reward, penalty), (go, ge, x), Route::Checked);
    reach_ports_give(&q, &t, (reward, penalty), (go, ge, x), Route::Whole);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3082-3085,457-460
// No NCBI counterpart (review RV_IMX9 R9-1): NCBI's count of extra cells, `x_dropoff / gap_extend +
// 3`, which the `Int4` instance forms in `Int4`, leaves `Int4` at a gap extension of 1 from an X-drop
// of 2^31 - 3 on, where the sums' bound of `dp_fits_int4` (`x + max(goe + gap_extend, -low) <=
// 2^31`, here `x + 2`) still holds. Scores 3000/-1 (the clamped X-drop is on the 32-bit lanes) and gap costs
// 0/1: at an X-drop of 2^31 - 4 (a count of 2^31 - 1) the call keeps the `Int4` instance, its walk
// checked; at 2^31 - 3 and 2^31 - 2 `dp_fits_int4` sends it past that instance, `Int4Checked` sees
// the count leave `Int4` (NCBI's run is undefined), and each scalar port and dispatch gives the
// 64-bit loops' alignment, 29997 at (12, 12) (line RG-XT's model of the ports, 2026-12-25; the same
// alignment as the `Int4` instance's below the edge). Before, the `Int4` instance ran these calls:
// a debug build stopped at the count (attempt to add with overflow) and a release build wrapped it.
#[test]
fn x_drops_whose_count_of_cells_leaves_int4_take_the_64_bit_loops() {
    use super::{extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch};
    use crate::common::GapEditOp::{Del, Ins, Sub};
    let (q, s) = (nt_codes("ACGTTGCAACGT"), nt_codes("ACGATGCACGGT"));
    let (reward, penalty) = (3000, -1);
    let matrix = super::build_blastna_matrix(reward, penalty);
    let wide = forward::<i64>(
        &q,
        &s,
        reward,
        penalty,
        &matrix,
        0,
        1,
        i32::MAX - 2,
        super::EVERY_ROW,
        &mut GapAlignScratch::new(),
    )
    .unwrap();
    assert_eq!((wide.0, wide.1, wide.2), (12, 12, 29_997));
    assert_eq!(wide.7, vec![Sub(7), Ins(1), Sub(2), Del(1), Sub(2)]);
    reach_ports_give(
        &q,
        &s,
        (reward, penalty),
        (0, 1, i32::MAX - 3),
        Route::Whole,
    );
    for x in [i32::MAX - 2, i32::MAX - 1] {
        reach_ports_give(&q, &s, (reward, penalty), (0, 1, x), Route::Checked);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4683-4712
// No NCBI counterpart: the gaps at the ends of a traceback's script (`trim_end_gaps`): each one's
// cost is added back, the alignment's ends move past it and the script loses it; past `Int4` the
// cost is summed in 64 bits (`Ins(2)` at 1073741823/1073741824 costs 3221225471, which overflowed
// the `i32` sum of before), so the score is the trimmed alignment's.
#[test]
fn trim_end_gaps_adds_back_each_end_gap() {
    use crate::common::GapEditOp::{Del, Ins, Sub};
    let mut ops = vec![Del(2), Ins(1), Sub(5), Del(1), Sub(4), Ins(3)];
    let (score, ends) = super::trim_end_gaps(&mut ops, 10, 5, 2, (100, 200, 1000, 2000));
    assert_eq!(score, 10 + (5 + 2 * 2) + (5 + 2) + (5 + 2 * 3));
    assert_eq!(ends, (101, 197, 1002, 2000));
    assert_eq!(ops, vec![Sub(5), Del(1), Sub(4)]);

    let mut ops = vec![Sub(7), Ins(2)];
    let (score, ends) = super::trim_end_gaps(
        &mut ops,
        -2_147_483_000,
        1_073_741_823,
        1_073_741_824,
        (0, 9, 0, 7),
    );
    assert_eq!(score, -2_147_483_000 + 3_221_225_471);
    assert_eq!(ends, (0, 7, 0, 7));
    assert_eq!(ops, vec![Sub(7)]);

    let mut ops = vec![Sub(3)];
    assert_eq!(
        super::trim_end_gaps(&mut ops, 42, 5, 2, (1, 4, 1, 4)),
        (42, (1, 4, 1, 4))
    );
    assert_eq!(ops, vec![Sub(3)]);
}

// No NCBI counterpart: `Int4Checked` holds NCBI's values in `Int4` and notes each sum and difference
// whose exact value leaves `Int4` (the operation's overflow), and no other: at the edges of `Int4`
// each operation gives the exact value, or, where it leaves `Int4`, the bound of `Int4` that it
// passed (whose run is dropped), and notes exactly the operations whose 64-bit value leaves `Int4`.
// NCBI's count of extra cells is formed from the exact gap costs and X-drop, as the 64-bit
// instance forms it, and noted from 2^31 on: at gap costs 0/1 an X-drop of 2^31 - 4 gives 2^31 - 1
// and one of 2^31 - 3 gives 2^31; at 2147483647/1, whose sum leaves `Int4` (the run's own
// `x_dropoff` holds `INT4_MAX`), the count is the 64-bit one, 2^31 + 3, and a forward
// traceback on `Int4Checked` there leaves the scratch's count of memory (`dp_mem_alloc`, which
// outlives the run) at that count plus 100, as the 64-bit loops do.
#[test]
fn int4_checked_notes_exactly_the_values_past_int4() {
    use super::{
        extend_gapped_one_direction_with_traceback_scalar_as as forward, DpScore, GapAlignScratch,
        Int4Checked, EVERY_ROW, NCBI_UNDEFINED,
    };
    let edges = [
        i32::MIN,
        i32::MIN + 1,
        -(1 << 30) - 1,
        -(1 << 30),
        -1,
        0,
        1,
        1 << 30,
        i32::MAX - 1,
        i32::MAX,
    ];
    // an operation's value and whether it was noted
    let noted = |f: &dyn Fn() -> Int4Checked| {
        NCBI_UNDEFINED.set(false);
        let v = f();
        (v.0, NCBI_UNDEFINED.get())
    };
    // the 64-bit value held in `Int4` (at the bound it passed) and whether it leaves `Int4`
    let int4 = |v: i64| {
        let held = v.clamp(i64::from(i32::MIN), i64::from(i32::MAX));
        (held as i32, held != v)
    };
    for a in edges {
        assert_eq!(noted(&|| -Int4Checked(a)), int4(-i64::from(a)), "-{a}");
        for b in edges {
            let (wa, wb) = (i64::from(a), i64::from(b));
            assert_eq!(
                noted(&|| Int4Checked(a) + Int4Checked(b)),
                int4(wa + wb),
                "{a} + {b}"
            );
            assert_eq!(
                noted(&|| Int4Checked(a) - Int4Checked(b)),
                int4(wa - wb),
                "{a} - {b}"
            );
            let sub_assign = || {
                let mut v = Int4Checked(a);
                v -= Int4Checked(b);
                v
            };
            assert_eq!(noted(&sub_assign), int4(wa - wb), "{a} -= {b}");
        }
    }

    // NCBI's count of extra cells: (count, noted), and the 64-bit instance's count
    let cells = |go: i32, ge: i32, x: i32| {
        NCBI_UNDEFINED.set(false);
        let c = Int4Checked::extra_cells(Int4Checked(go), Int4Checked(ge), Int4Checked(x));
        let wide = <i64 as DpScore>::extra_cells(i64::from(go), i64::from(ge), i64::from(x));
        assert_eq!(c, wide, "{go}/{ge} x {x}: the 64-bit count");
        (c, NCBI_UNDEFINED.get())
    };
    let top = 1usize << 31;
    assert_eq!(cells(5, 2, 30), (18, false));
    assert_eq!(cells(0, 1, i32::MAX - 3), (top - 1, false));
    assert_eq!(cells(0, 1, i32::MAX - 2), (top, true));
    assert_eq!(cells(i32::MAX, 1, 30), (top + 3, true));
    // 2147483647/2147483647: the count, 5, stays in `Int4` (the run notes its sum of the gap costs)
    assert_eq!(cells(i32::MAX, i32::MAX, 0), (5, false));

    let matrix = super::build_blastna_matrix(2, -3);
    let q = nt_codes("ACGTTGCAACGT");
    let (go, ge, x) = (i32::MAX, 1, 1 << 30);
    let mut sc = GapAlignScratch::new();
    let (_, defined) =
        ncbi_run(|| forward::<Int4Checked>(&q, &q, 2, -3, &matrix, go, ge, x, EVERY_ROW, &mut sc));
    assert!(!defined, "the sum of the gap costs leaves Int4");
    assert_eq!(
        sc.dp_mem_alloc,
        top + 3 + 100,
        "Int4Checked's count of memory"
    );
    let mut wide = GapAlignScratch::new();
    forward::<i64>(&q, &q, 2, -3, &matrix, go, ge, x, EVERY_ROW, &mut wide)
        .expect("the 64-bit loops give a result");
    assert_eq!(
        wide.dp_mem_alloc, sc.dp_mem_alloc,
        "the 64-bit loops' count of memory"
    );
}

// No NCBI counterpart (ws run 1 of daa02be928): past `Int4` an `Int4Checked` value is held at the
// bound of `Int4` that its exact value passed, so that the loops whose end such a value decides end
// where the exact values end them. At gap costs 1073741823/1073741824 (`gap_open_extend`, also the
// X-drop of the loops, is 2^31 - 1) row 0's first cell holds -(2^31 - 1) and its next score,
// -(2^31 - 1) - 2^30, leaves `Int4`: held at `INT4_MIN`, below `-x_dropoff`, it ends row 0 after
// that cell, as the 64-bit values do, where its two's complement value (+1073741825) had run row 0
// on to the end of the query: past the 1000 cells of a new scratch in the score-only port, a panic
// (ws run 1's regression rows `imx.p_bn_sum1`, `imx.p_dc_sum1` and `imx.p_mbng_sum1`, on a query of
// 3,000 letters), and over 999 cells of a traceback's row 0. A query of 1,500 random letters and a
// subject made from it with substitutions (scores 2/-3, X-drop 30): on `Int4Checked` the score-only
// port, forward and reversed, leaves every cell past column 1 untouched and the forward traceback a
// row 0 of its placeholder and one cell, and the ports and their dispatches give the results of the
// nearby gap costs 100000000/100000000, as `scalar_ports_past_int4_give_the_results_of_nearby_gap_costs`
// finds on shorter problems.
#[test]
fn int4_checked_values_past_int4_end_the_rows_where_the_exact_values_do() {
    use super::{
        blast_align_packed_nucl_scalar_as as packed,
        extend_gapped_one_direction_with_traceback_scalar_as as forward, GapAlignScratch,
        Int4Checked, Stop, EVERY_ROW, GAP_MININT,
    };
    let matrix = super::build_blastna_matrix(2, -3);
    let mut state = 0x3C6E_F372u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let q: Vec<u8> = (0..1_500).map(|_| next(4) as u8).collect();
    let s: Vec<u8> = q
        .iter()
        .map(|&c| if next(10) == 0 { (c + 1) & 3 } else { c })
        .collect();
    let packed_s = nt_packed(&s);
    let (far, near, x_drop) = (
        (1_073_741_823, 1_073_741_824),
        (100_000_000, 100_000_000),
        30,
    );
    // (query length, subject length, query offset, reverse, subject byte offset): the whole query
    // and the whole subject, forward and reversed
    let calls = [
        (q.len(), s.len(), -1, false, -1),
        (q.len(), s.len(), 0, true, 0),
    ];
    for (query_len, subject_len, query_offset, reverse, byte_offset) in calls {
        let what = format!("score only, reverse {reverse}");
        let mut sc = GapAlignScratch::new();
        let (got, defined) = ncbi_run(|| {
            packed::<Int4Checked>(
                &q,
                &packed_s,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                far.0,
                far.1,
                x_drop,
                reverse,
                byte_offset,
                EVERY_ROW,
                &mut sc,
            )
        });
        assert_eq!((got, defined), (Err(Stop::Undefined), false), "{what}");
        assert_eq!(
            sc.dp_mem_checked.len(),
            1_000,
            "{what}: the scratch's cells"
        );
        assert!(
            sc.dp_mem_checked[2..]
                .iter()
                .all(|c| c.best.0 == GAP_MININT && c.best_gap.0 == GAP_MININT),
            "{what}: row 0 ended after its first cell"
        );
        let run = |(go, ge): (i32, i32), simd: bool| {
            let mut sc = GapAlignScratch::new();
            let port = if simd {
                super::blast_align_packed_nucl_with_scratch
            } else {
                super::blast_align_packed_nucl_scalar
            };
            port(
                &q,
                &packed_s,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                go,
                ge,
                x_drop,
                reverse,
                byte_offset,
                &mut sc,
            )
        };
        let want = run(near, false);
        assert!(want.2 > 0, "{what}: the near extension found nothing");
        assert_eq!(run(far, false), want, "{what}: scalar port");
        assert_eq!(run(far, true), want, "{what}: dispatch");
    }

    let mut sc = GapAlignScratch::new();
    let (got, defined) = ncbi_run(|| {
        forward::<Int4Checked>(
            &q, &s, 2, -3, &matrix, far.0, far.1, x_drop, EVERY_ROW, &mut sc,
        )
    });
    assert!(
        matches!(got, Err(Stop::Undefined)) && !defined,
        "forward traceback on Int4Checked"
    );
    assert_eq!(
        sc.trace_rows[0].len(),
        2,
        "row 0: its placeholder and one cell"
    );
    let traceback = |(go, ge): (i32, i32), simd: bool| {
        let mut sc = GapAlignScratch::new();
        let port = if simd {
            super::extend_gapped_one_direction_with_traceback_with_scratch
        } else {
            super::extend_gapped_one_direction_with_traceback_scalar
        };
        port(&q, &s, 2, -3, &matrix, go, ge, x_drop, &mut sc)
    };
    let want = traceback(near, false);
    assert!(want.2 > 0, "the near forward traceback found nothing");
    assert_eq!(traceback(far, false), want, "forward traceback scalar port");
    assert_eq!(traceback(far, true), want, "forward traceback dispatch");
}

// No NCBI counterpart (p4ab row `pxe`): past the sums' bound of `dp_fits_int4` (under the gap-cost
// bound, an X-drop that comes within `max(goe + gap_extend, -low)` of 2^31) a call runs
// `Int4Checked` from its start, NCBI's values in `Int4` with each sum checked, and keeps its result
// where NCBI's run is defined. Scores 30000/-30000 (X-drops past the vector kernels), a query of 6
// random letters and a subject of 2,100 that begins with them (line RG-XT's model of the ports,
// 2026-12-25): row 0 runs down to its lowest score at or above `-x`, `L = -goe - (k - 1) *
// gap_extend`, and row 1 forms `L - goe - gap_extend` at column `k`. At gap costs 524288/1048576
// and X-drop 2144862209 (`x + goe + gap_extend = 2^31 + 1`) that sum is -2^31, in `Int4`: the
// call keeps `Int4Checked`'s result, that of the `Int4` instance with every row, 180000 at (6, 6);
// at gap costs 523265/1048577 and X-drop 2144863230 (the same `x + goe + gap_extend`) it is
// -2^31 - 1: `Int4Checked` sees it leave `Int4`, and the ports give the 64-bit loops' result (also
// 180000 at (6, 6)). One less on either X-drop takes the call under the bound, where the `Int4`
// instance runs, its walk checked.
#[test]
fn x_drops_near_2_31_keep_ncbis_values_until_a_sum_leaves_int4() {
    use super::{dp_fits_int4, MatrixBounds};
    let mut state = 0x6A09_E667u32;
    let mut base = move || {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        ((state >> 16) & 3) as u8
    };
    let q: Vec<u8> = (0..6).map(|_| base()).collect();
    let mut s: Vec<u8> = (0..2_100).map(|_| base()).collect();
    s[..6].copy_from_slice(&q);
    let (reward, penalty) = (30_000, -30_000);
    let bounds = MatrixBounds::of(&super::build_blastna_matrix(reward, penalty));
    let in_int4 = (524_288, 1_048_576, 2_144_862_209);
    let past_int4 = (523_265, 1_048_577, 2_144_863_230);
    for (go, ge, x) in [in_int4, past_int4] {
        assert_eq!(
            i64::from(x) + i64::from(go) + 2 * i64::from(ge),
            (1 << 31) + 1
        );
        let fits = |x: i32| {
            dp_fits_int4(go, ge, x, bounds, q.len(), s.len(), [&q[..], &s[..]])
                .map(|r| r.walk_checked)
        };
        assert_eq!(fits(x), None, "{go}/{ge} x {x}: past the sums' bound");
        assert_eq!(fits(x - 1), Some(true), "{go}/{ge} x {x}: one less");
    }
    reach_ports_give(&q, &s, (reward, penalty), in_int4, Route::Kept);
    reach_ports_give(&q, &s, (reward, penalty), past_int4, Route::Checked);
}

// No NCBI counterpart: the score-only kernel of `utils/x_xdrop_ntso.rs` (LOSAT_X_DPNTSO) against
// the scalar port of `s_BlastAlignPackedNucl`, on every instance the CPU runs (SSE4.1 and
// AVX2, or NEON),
// both directions, related and unrelated sequences, ambiguity codes and the gap letter in the
// query, several scores, gap costs and X-drops (some past what the 8-bit lanes hold: the kernel
// declines them), queries of nearly one letter (many equal best scores: NCBI keeps the first
// cell), and long related pairs whose band crosses the rows' first size (the rows move down,
// `NtSoRows::room`). In a debug build each block also asserts that it loads inside its buffers.
// One set of rows serves every call and must be all zero after each.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[test]
fn ntso_kernel_gives_the_scalar_ports_results() {
    use crate::utils::x_xdrop_ntso::{align, NtSoRows};
    #[cfg(target_arch = "aarch64")]
    let levels = [2u8];
    #[cfg(target_arch = "x86_64")]
    let levels = {
        let mut levels = Vec::new();
        if is_x86_feature_detected!("ssse3") && is_x86_feature_detected!("sse4.1") {
            levels.push(1u8);
            if is_x86_feature_detected!("avx2")
                && is_x86_feature_detected!("bmi1")
                && is_x86_feature_detected!("lzcnt")
                && is_x86_feature_detected!("popcnt")
            {
                levels.push(2u8);
            }
        }
        levels
    };
    let mut state = 0x2545_F491u32;
    let mut next = move |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 8) % n
    };
    let scorings = [
        (1, -2),
        (1, -3),
        (2, -3),
        (1, -1),
        (2, -5),
        (4, -5),
        (5, -4),
    ];
    let gaps = [
        (5, 2),
        (2, 2),
        (0, 2),
        (3, 1),
        (4, 4),
        (0, 8),
        (1, 8),
        (0, 1),
        (6, 3),
    ];
    let mut rows = NtSoRows::new();
    let (mut ran, mut declined, mut far) = (0u32, 0u32, 0usize);
    for case in 0..600 {
        let (reward, penalty) = scorings[next(scorings.len() as u32) as usize];
        let (gap_open, gap_extend) = gaps[next(gaps.len() as u32) as usize];
        let x_drop = match next(4) {
            0 => 1 + next(12) as i32,
            1 => 10 + next(30) as i32,
            2 => 1 + next(130) as i32,
            _ => 20 + next(80) as i32,
        };
        let matrix = super::build_blastna_matrix(reward, penalty);
        let long = case % 50 == 7;
        let len = if long {
            2500 + next(1500) as usize
        } else {
            20 + next(300) as usize
        };
        let related = long || next(3) != 0;
        let low = case % 9 == 4;
        let q: Vec<u8> = (0..len)
            .map(|_| match next(60) {
                2.. if low && next(10) != 0 => 1,
                0 => 4 + next(11) as u8,
                1 if !long => 15,
                _ => next(4) as u8,
            })
            .collect();
        let mut s = Vec::with_capacity(len + 8);
        for (i, &c) in q.iter().enumerate() {
            if !related {
                s.push(next(4) as u8);
                continue;
            }
            match next(if long { 80 } else { 25 }) {
                0 => s.extend([c & 3, next(4) as u8]),
                1 if i > 0 => {}
                2..=4 => s.push(next(4) as u8),
                _ => s.push(c & 3),
            }
        }
        while s.len() < 16 {
            s.push(next(4) as u8);
        }
        // unequal lengths on either side of the seed: the band meets the end of the shorter
        // side (rows = subject bases, columns = query letters, never the other way round)
        let mut q = q;
        let (mut s_shift, mut q_shift) = (0usize, 0usize);
        match next(6) {
            0 => s.extend((0..1 + next(400)).map(|_| next(4) as u8)),
            1 => q.extend((0..1 + next(400)).map(|_| next(4) as u8)),
            2 => {
                s_shift = 1 + next(400) as usize;
                let mut p: Vec<u8> = (0..s_shift).map(|_| next(4) as u8).collect();
                p.extend_from_slice(&s);
                s = p;
            }
            3 => {
                q_shift = 1 + next(400) as usize;
                let mut p: Vec<u8> = (0..q_shift).map(|_| next(4) as u8).collect();
                p.extend_from_slice(&q);
                q = p;
            }
            _ => {}
        }
        // NCBI2NA: four bases a byte, the first in the high bits
        let mut packed = vec![0u8; s.len() / 4 + 1];
        for (k, &b) in s.iter().enumerate() {
            packed[k / 4] |= b << (2 * (3 - k % 4));
        }
        let mut qs = next(q.len() as u32) as usize;
        let mut ss = (qs + s_shift + next(9) as usize)
            .saturating_sub(q_shift)
            .min(s.len() - 8);
        if case % 20 == 7 {
            // a left extension that starts at the last letter of the query and crosses it all
            qs = q.len() - super::COMPRESSION_RATIO;
            ss = (s.len() - super::COMPRESSION_RATIO) & !3;
        }
        let adjustment = super::COMPRESSION_RATIO - (ss % super::COMPRESSION_RATIO);
        let (mut q_length, mut s_length) = (qs + adjustment, ss + adjustment);
        if q_length > q.len() || s_length > s.len() {
            q_length = q_length.saturating_sub(super::COMPRESSION_RATIO);
            s_length = s_length.saturating_sub(super::COMPRESSION_RATIO);
        }
        let mut calls = vec![(q_length, s_length, 0isize, true, 0isize)];
        if q_length < q.len() && s_length < s.len() {
            calls.push((
                q.len() - q_length,
                s.len() - s_length,
                q_length as isize - 1,
                false,
                ((s_length + 3) / super::COMPRESSION_RATIO) as isize - 1,
            ));
        }
        for (query_len, subject_len, query_offset, reverse, byte_offset) in calls {
            let want = super::blast_align_packed_nucl_scalar(
                &q,
                &packed,
                query_len,
                subject_len,
                query_offset,
                &matrix,
                gap_open,
                gap_extend,
                x_drop,
                reverse,
                byte_offset,
                &mut super::GapAlignScratch::new(),
            );
            for &level in &levels {
                let got = align(
                    &mut rows,
                    &q,
                    &packed,
                    query_len,
                    subject_len,
                    query_offset,
                    &matrix,
                    gap_open,
                    gap_extend,
                    x_drop,
                    reverse,
                    byte_offset,
                    level,
                );
                assert!(
                    rows.x_all_zero(),
                    "case {case} level {level}: rows left dirty"
                );
                match got {
                    Some((b, a, score, cells)) => {
                        ran += 1;
                        far = far.max(b);
                        assert_eq!(
                            (b, a, score, cells as usize),
                            want,
                            "case {case} level {level} reverse {reverse} x {x_drop} \
                             {reward}/{penalty} gaps {gap_open}/{gap_extend} len {len}"
                        );
                    }
                    None => declined += 1,
                }
            }
        }
    }
    if !levels.is_empty() {
        assert!(ran > 10 * declined.max(1), "ran {ran} declined {declined}");
        // a best cell past the lanes the rows hold: the rows moved down (`NtSoRows::room`)
        assert!(
            far > rows.x_lanes(),
            "the long pairs did not move the rows ({far})"
        );
    }
}

// The two halves' sum (NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3014,4715)
// up to 2^31 - 2 and past it, for the largest reward (32766) and the largest of the 16-bit
// lanes (2000), both on the 32-bit lanes at these X-drops; both sums pass `Int4` inside one half too.
#[test]
fn a_dp_score_past_int4_is_the_mark() {
    use super::*;
    use crate::core::score_limit::past_limit;
    for (reward, letters, right) in [
        (32_766, 65_540, Some(2_147_483_640)),
        (32_766, 65_541, None),
        (32_766, 131_080, None),
        (2_000, 1_073_741, Some(2_147_482_000)),
        (2_000, 1_073_800, None),
    ] {
        let query = test_letters(letters);
        let packed: Vec<u8> = query
            .chunks(4)
            .map(|four| {
                let shifted = four.iter().zip([6, 4, 2, 0]);
                shifted.fold(0, |byte, (letter, shift)| byte | (letter << shift))
            })
            .collect();
        let matrix = build_blastna_matrix(reward, -reward);
        let (gap_open, gap_extend, x_drop) = (3 * reward, 2 * reward, 20 * reward);
        let mut scratch = GapAlignScratch::new();
        for start in [5, letters / 2, letters - 9] {
            let prelim = extend_gapped_heuristic_with_scratch(
                &query,
                &packed,
                letters,
                start,
                start,
                1,
                reward,
                -reward,
                &matrix,
                gap_open,
                gap_extend,
                x_drop,
                &mut scratch,
                true,
            );
            let traced = extend_gapped_heuristic_with_traceback_with_scratch(
                &query,
                &query,
                start,
                start,
                1,
                reward,
                -reward,
                &matrix,
                gap_open,
                gap_extend,
                x_drop,
                &mut scratch,
            );
            for (stage, score, ends) in [
                ("score only", prelim.4, (prelim.0, prelim.1)),
                ("traceback", traced.4, (traced.0, traced.1)),
            ] {
                let what = format!("{stage}, {letters} x {reward} from {start}");
                assert_eq!(ends, (0, letters), "{what}");
                match right {
                    Some(right) => assert_eq!(score, right, "{what}"),
                    None => assert!(past_limit(score), "{what}: {score}"),
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:423-429,3061-3085
// The scalar ports' own score of one half up to 2^31 - 2 and past it (`DpScore::score`): the vector
// kernels take such a call in a search, and the ports run it with `LOSAT_X_DP32=0`, without
// kernels and past the lanes' X-drops.
#[test]
fn a_scalar_ports_score_past_int4_is_the_mark() {
    use super::*;
    use crate::core::score_limit::past_limit;
    let reward = 32_766;
    let matrix = build_blastna_matrix(reward, -reward);
    let (go, ge, x) = (3 * reward, 2 * reward, 20 * reward);
    for (letters, right) in [
        (65_540, Some(2_147_483_640)),
        (65_541, None),
        (70_000, None),
    ] {
        let q = test_letters(letters);
        let mut sc = GapAlignScratch::new();
        let forward = extend_gapped_one_direction_with_traceback_scalar(
            &q, &q, reward, -reward, &matrix, go, ge, x, &mut sc,
        );
        let reverse = extend_gapped_reverse_with_traceback_scalar(
            &q, &q, letters, letters, &matrix, go, ge, x, &mut sc,
        );
        let packed = blast_align_packed_nucl_scalar(
            &q,
            &nt_packed(&q),
            letters,
            letters,
            -1,
            &matrix,
            go,
            ge,
            x,
            false,
            -1,
            &mut sc,
        );
        for (port, ends, score) in [
            ("forward", (forward.0, forward.1), forward.2),
            ("reverse", (reverse.0, reverse.1), reverse.2),
            ("score only", (packed.0, packed.1), packed.2),
        ] {
            assert_eq!(ends, (letters, letters), "{port}, {letters} letters");
            match right {
                Some(right) => assert_eq!(score, right, "{port}, {letters} letters"),
                None => assert!(past_limit(score), "{port}, {letters} letters: {score}"),
            }
        }
    }
}

/// `count` letters 0 to 3 without a period.
fn test_letters(count: usize) -> Vec<u8> {
    let mut state = 1u32;
    let mut next = || {
        state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        (state >> 30) as u8
    };
    (0..count).map(|_| next()).collect()
}
