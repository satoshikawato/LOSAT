//! LOSAT-only tests of the negative index against the unmodified word scans.
use super::*;
use crate::algorithm::tblastx::blast_aascan::{s_blast_aa_scan_subject, BlastOffsetPair};
use crate::algorithm::tblastx::lookup::x_lookup_table_for_profile;
use crate::config::ScoringMatrix;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:438-453
fn make_frame(frame: i8, letters: &[u8]) -> QueryFrame {
    let mut aa_seq = vec![0];
    aa_seq.extend_from_slice(letters);
    aa_seq.push(0);
    QueryFrame {
        frame,
        aa_seq,
        aa_seq_nomask: None,
        aa_len: letters.len(),
        orig_len: 3 * letters.len() + 2,
        seg_masks: Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-127
#[test]
fn word_index_aa_matches_full_neighbour_scan() {
    let letters = [1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20];
    let query = vec![vec![make_frame(1, &letters)]];
    let mut pairs = vec![BlastOffsetPair::default(); 1024];
    let mut state = 99u32;
    for width in 2..=4 {
        let table = x_lookup_table_for_profile(&query, 11, ScoringMatrix::Blosum62, width);
        let gate = Gate::aa(&table).unwrap();
        let mut found = [0; 2];
        for sample in 0..128 {
            let mut subject = [0u8; 33];
            for residue in &mut subject {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                *residue = (state % BLASTAA_SIZE as u32) as u8;
            }
            if sample % 3 == 0 {
                subject[14..].copy_from_slice(&letters);
            }
            let end = subject.len() as i32;
            let mut range = [0, 0, end - width as i32];
            let hits = s_blast_aa_scan_subject(
                &table,
                &subject,
                &[(0, end)],
                &mut pairs,
                1024,
                &mut range,
            );
            let possible = gate.keys(&subject).any(|word| gate.accepts(word));
            assert_eq!(possible, hits > 0);
            found[possible as usize] += 1;
        }
        assert!(found[1] > 0);
        if width >= 3 {
            assert!(found[0] > 0);
        }
        assert!(gate.keys(&[1]).any(|word| gate.accepts(word)));
        assert!(gate.keys(&[255; 8]).any(|word| gate.accepts(word)));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:269-384
#[test]
fn word_index_compressed_uses_live_mapping_and_handles_invalid_letters() {
    let mut table = BlastCompressedAaLookupTable::new(5, 20.0).unwrap();
    let word = [1, 3, 4, 5, 6];
    assert!(table.add_unencoded(&word, 0));
    table.finalize();
    let gate = Gate::reference(&table).unwrap();
    let mut pairs = vec![BlastOffsetPair::default(); 32];
    for bad in 0u8..28 {
        let mut subject = vec![bad; 9];
        for with_hit in [false, true] {
            if with_hit {
                subject.extend_from_slice(&word);
            }
            let end = subject.len() as i32;
            let hits = table.scan_subject(
                &subject,
                &[(0, end)],
                &mut pairs,
                32,
                &mut [0, 0, end - 5],
            );
            assert_eq!(hits > 0, with_hit);
            assert_eq!(gate.keys(&subject).any(|key| gate.accepts(key)), with_hit);
        }
    }
    table.scaled_compress_table_u8[1] = -1;
    assert!(Gate::reference(&table).is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,804-812
#[test]
fn word_index_six_frames_are_atomic_and_do_not_cross_frame_boundaries() {
    let index = WordIndex::default();
    let pv = [0u32; 1024];
    let gate = Gate {
        width: 3,
        alphabet: 0,
        scaled: None,
        pv: &pv,
        shift: 5,
    };
    let frames: Vec<_> = [1, 2, 3, -1, -2, -3]
        .into_iter()
        .enumerate()
        .map(|(i, frame)| make_frame(frame, &[i as u8 + 1; 6]))
        .collect();
    for family in [5, 6] {
        let scheme = [family, 3, 1, 0];
        gate.record_frames(&index, 10, scheme, &frames[..5]);
        assert!(!index.known(10u32, scheme));
        gate.record_frames(&index, 10, scheme, &frames);
        assert!(index.excludes(10u32, scheme, |key| gate.accepts(key)));
        assert!(!index.excludes(10u32, [family, 3, 2, 0], |_| false));
        assert!(!index.excludes(10u32, [family, 4, 1, 0], |_| false));
        let crossing = gate.keys(&[1, 1, 2]).next().unwrap();
        assert!(index.excludes(10u32, scheme, |key| key == crossing));
        for residue in 1u8..=6 {
            let key = gate.keys(&[residue; 3]).next().unwrap() as usize;
            let mut one = pv;
            one[key >> 5] |= 1 << (key & 31);
            let changed = Gate { pv: &one, ..gate };
            assert!(!index.excludes(10u32, scheme, |word| changed.accepts(word)));
        }
    }
}
