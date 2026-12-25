// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
use super::*;

// Check empty keys, >255 rows, same-offset ties and gaps at both boundaries.
#[test]
fn word_index_mu_delta_and_count_overflow() {
    let mut data: Vec<(u16, u16)> = (0..600).map(|row| (row, 0)).collect();
    data.extend([(1, 255), (2, 511), (3, 1021), (4, 65532), (5, 65532)]);
    let split = data.len();
    data.extend([(8, 1), (9, 1), (0, 2)]);
    let mut start = [0, 0, split as u32, split as u32, data.len() as u32];
    assert!(mu_pack(&mut start.clone(), &data, 10).is_none());
    let lists = MuLists::Packed(mu_pack(&mut start, &data, 2048).unwrap());
    let part = MuBlock {
        rows: (0u16..600).collect::<Vec<_>>().into_boxed_slice(),
        max_len: 65535,
        start: start.to_vec().into_boxed_slice(),
        lists,
    };
    assert!(part.is_empty(0) && part.is_empty(2));
    assert!(!part.is_empty(1) && !part.is_empty(3));
    let mut actual = Vec::new();
    for k in 0..4 {
        part.visit(k, |row, s| actual.push((row, s)));
    }
    assert_eq!(actual, data);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
#[test]
fn word_index_mu_lists_match_every_offset() {
    use crate::seqdb::{SeqDb, SeqType};
    let base = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db/prot_v4");
    let db = SeqDb::open(base.to_str().unwrap(), SeqType::Protein).unwrap();
    let range = db.next_block(0, 1 << 20).unwrap();
    let block = db.read_protein_search_block(range).unwrap();
    let expected = Positions::build(&block).unwrap();
    for compact in [false, true] {
        let index = WordIndex::default();
        index.record_mu(range, &block, compact);
        let stored = index.mu_block(range).unwrap();
        assert_eq!(stored.eligible, expected.eligible);
        assert!(stored.cost() <= BUDGET);
        let mut rows = Vec::new();
        for part in &stored.blocks {
            let lengths: Vec<_> = part.rows.iter().map(|&r| block.protein(r as usize).len()).collect();
            assert!(lengths.iter().sum::<usize>() <= MU_LETTERS);
            assert_eq!(lengths.last(), Some(&part.max_len));
            rows.extend(lengths);
        }
        assert!(rows.is_sorted());
        for key in 0..KEYS {
            let mut actual = Vec::new();
            for part in &stored.blocks {
                let first = actual.len();
                part.visit(key, |row, s| actual.push((row, s)));
                assert!(actual[first..].is_sorted_by_key(|&(row, s)| (s, row)));
                assert_eq!(part.is_empty(key), first == actual.len());
            }
            actual.sort_unstable();
            assert_eq!(actual.as_slice(), expected.get(key), "key={key} compact={compact}");
        }
    }
}
