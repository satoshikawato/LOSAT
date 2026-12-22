use super::blast_get_start_for_gapped_alignment_nucl;

// `x_same_matrix_fold` (wasm32's `x_same_matrix`) against the slice comparison: equal matrices,
// and a matrix that differs from the cached one in one cell by one bit (every cell, every bit),
// or in its sign.
#[test]
fn x_same_matrix_is_the_slice_comparison() {
    use super::{x_same_matrix, x_same_matrix_fold, BlastnaMatrix};
    let mut cached: BlastnaMatrix = [0; 256];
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
// PD-LOSAT-NCBI-DEFECTS exception #9999 (Owner 2026-12-22 13:49 JST 「推奨通り」: Q-BN-INTMAX=A).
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
    assert!(super::dp_fits_int4(near.0, near.1));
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
                assert!(!super::dp_fits_int4(gap_open, gap_extend));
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

// No NCBI counterpart: the bound of the `Int4` instance (`dp_fits_int4`), at its edge and at the
// gap costs of the test above.
#[test]
fn dp_fits_int4_is_the_bound_on_the_gap_costs() {
    use super::dp_fits_int4;
    // 2 * (536870909 + 2) + 2 = 2^30
    assert!(dp_fits_int4(536_870_909, 2));
    assert!(!dp_fits_int4(536_870_910, 2));
    assert!(dp_fits_int4(1 << 29, 0));
    assert!(!dp_fits_int4(1 << 29, 1));
    assert!(dp_fits_int4(0, 0));
    assert!(dp_fits_int4(5, 2));
    assert!(dp_fits_int4(100_000_000, 100_000_000));
    assert!(!dp_fits_int4(400_000_000, 400_000_000));
    assert!(!dp_fits_int4(i32::MAX, i32::MAX));
    assert!(!dp_fits_int4(i32::MAX, 0));
    assert!(!dp_fits_int4(-1, 2));
    assert!(!dp_fits_int4(2, -1));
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
            assert!(super::dp_fits_int4(gap_open, gap_extend));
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
                    &mut b,
                );
                assert_eq!(wide, narrow, "{what}: reverse traceback");
            }
        }
    }
}
