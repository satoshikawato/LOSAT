use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
#[test]
fn pssm_triplet_hit_matches_scalar_across_signed_boundaries() {
    let mut state = 123_456u32;
    for window in [4, 40, 100_000] {
        for offset in [0, window, (1 << 30) - 2 * window - 512] {
            assert!(XHitBf::fits(offset, 256, window, 3));
            for s in 0..256 {
                let here = s + offset;
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                for last in [
                    -(1 << 30),
                    (1 << 30) - 1,
                    state as i32,
                    -window,
                    here - window,
                    here - window + 1,
                    here - 3,
                    here - 2,
                    here,
                    here + 1,
                ] {
                    for flag in [0, 1] {
                        let mut old = DiagStruct::default();
                        old.set_last_hit(last);
                        old.set_flag(flag);
                        let mut new = old;
                        let expected = x_test_hit(&mut old, s, offset, window, 3);
                        assert_eq!(triplet_hit(&mut new, s, offset, window), expected);
                        assert_eq!(new, old);
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-99
#[test]
fn psi_first_pass_keeps_narrow_inline_and_overflow_chain_order() {
    let mut cells = vec![BackboneCell16::default(); 1 << 15];
    cells[1057] = BackboneCell16 {
        num_used: 5,
        entries: [0, 0, 0],
    };
    cells[2114] = BackboneCell16 {
        num_used: 3,
        entries: [1022, 5, 0],
    };
    let mut pv = vec![0u32; 1024];
    for key in [1057usize, 2114] {
        pv[key >> 5] |= 1 << (key & 31);
    }
    let table = BlastAaLookupTable {
        backbone: cells.into(),
        overflow: vec![4u16, 2, 1, 3, 0].into(),
        pv,
        frame_bases: vec![0],
        num_contexts: 1,
        query_length: 1025,
        word_length: 3,
        alphabet_size: BLASTAA_SIZE as i32,
        charsize: 5,
        mask: 0x7fff,
        longest_chain: 5,
        threshold: 11,
        row_max: Vec::new(),
    };
    let packed = PackedTriplets::narrow(&table, 40).unwrap();
    let mut subject = vec![1; 67];
    subject.extend_from_slice(&[2; 132]);
    let mut got = Vec::new();
    packed.scan(&subject, |q, s| got.push((q, s)));
    let mut expected = Vec::new();
    for (s, word) in subject.windows(3).enumerate() {
        let key = word.iter().fold(0usize, |k, &x| (k << 5) | usize::from(x));
        for &q in table.backbone[key].hits(&table.overflow) {
            expected.push((i32::from(q), s as i32));
        }
    }
    assert_eq!(got, expected);
    assert!(PackedTriplets::narrow(&table, 0).is_none());
}
