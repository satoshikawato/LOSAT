// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:472-550
use super::*;

#[test]
fn word_index_rps_first_and_last_offsets() {
    let letters = [1, 2, 3, 4, 5, 6];
    let mut pv = vec![0u64; crate::seqdb::rps::RPS_BACKBONE_SIZE as usize / 64];
    let empty = |bits: &[u64], subject: &[u8]| {
        let table = RpsTable { cells: &[], overflow: &[], pv: bits };
        word_index_empty(&table, subject)
    };
    assert!(empty(&pv, &letters));
    assert!(!empty(&pv, &letters[..1]));
    for word in letters.windows(RPS_WORDSIZE) {
        let key = word.iter().fold(0usize, |acc, &c| {
            (acc << crate::seqdb::rps::RPS_CHARSIZE) | usize::from(c)
        });
        pv[key / 64] = 1u64 << (key % 64);
        assert!(!empty(&pv, &letters));
        pv[key / 64] = 0;
    }
}
