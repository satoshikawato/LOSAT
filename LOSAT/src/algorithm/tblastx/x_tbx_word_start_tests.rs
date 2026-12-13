use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
// Every state occurs in each of the four fields. Permute the other
// fields so a borrow into the next lane will change its result.
#[test]
fn four_cells_match_the_ordered_state_machine() {
    for (s, window) in [(0, 4), (19, 40), (113, 200), (30000, 2767), (2, 32765)] {
        let sweep = Sweep::new(s, window);
        for i in 0..=u16::MAX {
            let mut cells = [i, !i, i.rotate_left(9), i.wrapping_mul(173)];
            let mut scalar = cells;
            let mut mask = 0;
            for (lane, at) in [3, 1, 0, 2].into_iter().enumerate() {
                if flat_step(&mut scalar[at], s, window) {
                    mask |= 1u64 << (16 * lane + 15);
                }
            }
            // SAFETY: the four distinct indices cover the array.
            let got = unsafe { sweep.scatter(&mut cells, &[3, 1, 0, 2]) };
            assert_eq!(got, mask);
            assert_eq!(cells, scalar);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
// Compute both maxima directly, including ties, for all score triples.
#[test]
fn all_word_starts_match_direct_forward_then_reverse() {
    let tables = Tables::shared();
    assert_eq!(tables.codes.iter().copied().max(), Some(252));
    for (i, &code) in tables.codes.iter().enumerate() {
        let i = i as i32;
        let values = [(i >> 8) - 4, ((i >> 4) & 15) - 4, (i & 15) - 4];
        let [a, b, c] = values;
        if a + b + c < 2 {
            assert_eq!(code, 0);
            continue;
        }
        let prefixes = [0, a, a + b, a + b + c];
        let maximum = *prefixes.iter().max().unwrap();
        let end = prefixes.iter().position(|&v| v == maximum).unwrap();
        let first = *prefixes[..=end].iter().min().unwrap();
        let start = prefixes[..=end].iter().rposition(|&v| v == first).unwrap();
        let stored = tables.states[usize::from(code)];
        assert_eq!(best_of(stored.current), (maximum, end as u32));
        let expected = (maximum - first, (end - start) as u32);
        assert_eq!(best_of(stored.best), expected);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
// Compare continuation with complete left walks, using different
// sentinel positions in the two buffers and mixed X-drop values.
#[test]
fn resuming_after_the_seed_preserves_left_score_and_length() {
    let tables = Tables::shared();
    let mut rng = 918273u32;
    let mut residue = || {
        rng = rng.wrapping_mul(1664525).wrapping_add(1013904223);
        ((rng >> 8) % 27 + 1) as u8
    };
    let mut tested = 0;
    for i in 0..4096 {
        let mut q = vec![0u8; 4 + i % 36];
        let mut s = vec![0u8; 4 + (i * 17) % 47];
        for c in q[1..].iter_mut().chain(&mut s[1..]) {
            *c = residue();
        }
        let a = q.len() - 3;
        let b = s.len() - 3;
        if i % 2 == 0 {
            s[b..].copy_from_slice(&q[a..]);
        }
        let word = [s[b], s[b + 1], s[b + 2]];
        let code = tables.code(&q[a..], word);
        if code == 0 {
            continue;
        }
        tested += 1;
        let state = tables.states[usize::from(code)];
        let d = best_of(state.current).1 as usize;
        for dropoff in [9, 15, 16, 32, 127] {
            // SAFETY: both arrays have a leading zero, all bytes
            // are <32, and the tested walks move to the left.
            let (reference, got) = unsafe {
                let qp = q.as_ptr().add(a - 1);
                let sp = s.as_ptr().add(b - 1);
                let ptr = tables.keys.as_ptr();
                let r = walk::<false, u8>(ptr, qp.add(d), sp.add(d), dropoff, 0);
                let next = finish_left(&tables.keys, qp, sp, state, dropoff);
                ((r.0, r.1), next)
            };
            assert_eq!(reference, got);
        }
    }
    assert!(tested > 1000);
}
