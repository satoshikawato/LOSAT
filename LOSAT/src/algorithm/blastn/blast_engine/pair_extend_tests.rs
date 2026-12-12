use super::*;

#[test]
fn compact_offset_pair_roundtrip() {
    for q in [1, 2, 0x0100_0001, u32::MAX] {
        for s in [0, 1, 0x0100_0000, u32::MAX as usize - 1] {
            let pair = OffsetPair::from_lookup(q, s, s + 1);
            assert_eq!(pair.q_off as usize, q as usize - 1);
            assert_eq!(pair.s_off as usize, s);
            assert_eq!(pair.s_range as usize, s + 1);
        }
    }
}

// debug_enabled uses the scalar NCBI walk and counts each comparison.
// Exercise all alignments, range ends, short tails, and sentinel positions.
#[test]
fn packed_word_matches_scalar_walk() {
    let mut state = 0x59ab_ce03_u32;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        state
    };
    for round in 0u32..320 {
        let len = 12 + next() as usize % 90;
        let mut packed = vec![0u8; len.div_ceil(4)];
        let pad = next() as usize % 5;
        let mut query = vec![15; len + pad + 2];
        for s in 0..len {
            let b = (next() & 3) as u8;
            packed[s / 4] |= b << (6 - 2 * (s % 4));
            query[pad + 1 + s] = if next().is_multiple_of(1 + round % 41) {
                (next() & 15) as u8
            } else {
                b
            };
        }
        for kmer_start in 0..=len - 12 {
            let run = |debug_enabled: bool, s_range: usize, extra: usize| {
                word_extend_pair(
                    &WordExtend {
                        small_na_word: &None,
                        small_na_aligned_one_byte: false,
                        subject_masked: s_range != len,
                        word_length: 12 + extra,
                        lut_word_length: 12,
                        search_seq_packed: &packed,
                        encoded_query_concat_blastna_with_sentinels: &query,
                        debug_enabled,
                    },
                    LutHit {
                        q_off0: pad + kmer_start,
                        kmer_start,
                        q_context_start: pad,
                        q_context_end: pad + len,
                        s_range,
                    },
                    &mut 0,
                    &mut 0,
                )
            };
            for end in [len, kmer_start + 12, (kmer_start + 17).min(len)] {
                for extra in [1, 3, 4, 5, 8, 16, 31] {
                    assert_eq!(run(false, end, extra), run(true, end, extra));
                }
            }
        }
    }
}
