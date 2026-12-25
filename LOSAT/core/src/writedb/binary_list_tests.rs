//! The binary GI lists that NCBI BLAST+ 2.17.0 blastdb_aliastool wrote (probes G03, G13 of row
//! RG-D2a; the fixture rows of `tests/fixtures/blastdb_aliastool` compare whole runs).

use super::write_gi_list;
use crate::seqdb::id_list::read_gi_list;

/// The writes of a binary GI list of `ids`, one word each.
fn words(ids: &[i64]) -> Vec<Vec<u8>> {
    let mut words = Vec::new();
    write_gi_list(ids, &mut |word| words.push(word.to_vec()));
    words
}

#[test]
fn four_byte_gis_sorted_with_repeats() {
    let words = words(&[105, 101, 105, 5]);
    assert!(words.iter().all(|word| word.len() == 4), "{words:?}");
    let bytes = words.concat();
    assert_eq!(
        bytes,
        [
            0xFF, 0xFF, 0xFF, 0xFF, 0, 0, 0, 4, 0, 0, 0, 5, 0, 0, 0, 0x65, 0, 0, 0, 0x69, 0, 0, 0,
            0x69
        ]
    );
    assert_eq!(read_gi_list(&bytes), Ok(vec![5, 101, 105, 105]));
}

#[test]
fn a_negative_or_wide_gi_makes_eight_byte_words() {
    let words = words(&[101, -5, 0, 4_294_967_297]);
    // NCBI writes the first two words as 4 bytes each, then one 8-byte word per id.
    let lengths: Vec<usize> = words.iter().map(Vec::len).collect();
    assert_eq!(lengths, [4, 4, 8, 8, 8, 8]);
    let bytes = words.concat();
    assert_eq!(&bytes[..8], &[0xFF, 0xFF, 0xFF, 0xFE, 0, 0, 0, 4]);
    assert_eq!(&bytes[8..16], &(-5i64).to_be_bytes());
    assert_eq!(&bytes[32..40], &4_294_967_297i64.to_be_bytes());
    assert!(
        read_gi_list(&bytes).is_err(),
        "NCBI's GI reader takes -1 lists only"
    );
}

#[test]
fn no_gis() {
    assert_eq!(words(&[]), [[0xFF, 0xFF, 0xFF, 0xFF], [0, 0, 0, 0]]);
}
