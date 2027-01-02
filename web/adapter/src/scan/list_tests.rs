use std::ops::IndexMut;

use super::super::ResidueCounts;
use super::*;

impl FromIterator<ScanRecord> for RecordList {
    fn from_iter<I: IntoIterator<Item = ScanRecord>>(records: I) -> Self {
        let mut list = Self::default();
        records.into_iter().for_each(|record| list.push(record));
        list
    }
}

impl IndexMut<usize> for RecordList {
    fn index_mut(&mut self, at: usize) -> &mut ScanRecord {
        match at.checked_sub(Self::BLOCK) {
            None => &mut self.first[at],
            Some(at) => &mut self.later[at / Self::BLOCK][at % Self::BLOCK],
        }
    }
}

// Over two borders of blocks, the list gives what a `Vec` of the same records gives, no block has
// room for more than `BLOCK` records, and the records of a full block stay where they are.
#[test]
fn the_list_agrees_with_a_vec_over_the_borders_of_its_blocks() {
    let (mut list, mut want) = (RecordList::default(), Vec::new());
    assert!(list.is_empty());
    let mut first = std::ptr::null();
    for at in 0..2 * RecordList::BLOCK + 2 {
        let record = ScanRecord {
            id: at.to_string(),
            header_offset: at as u64,
            sequence_offset: 0,
            end_offset: 0,
            length: 0,
            residue_counts: ResidueCounts::from_counts(&[0; 256]),
        };
        list.push(record.clone());
        want.push(record);
        assert_eq!((list.len(), list.is_empty()), (want.len(), false));
        assert_eq!(list[at], want[at]);
        if at + 1 == RecordList::BLOCK {
            first = &list[0];
        }
    }
    assert!(list.iter().eq(&want));
    assert!((0..want.len()).all(|at| list[at] == want[at]));
    assert!(std::ptr::eq(first, &list[0]));
    assert_eq!(list.later.len(), 2);
    assert!(std::iter::once(&list.first)
        .chain(&list.later)
        .all(|block| block.capacity() <= RecordList::BLOCK));
}
