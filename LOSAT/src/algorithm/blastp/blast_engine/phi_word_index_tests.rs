// NCBI reference (598d8ae6): c++/src/algo/blast/core/pattern.c:104-141
use super::*;
use crate::algorithm::phi_search::pattern::PatternKind;
use crate::algorithm::phi_search::scan::subject_hits;
use crate::seqdb::word_index::WordIndex;

#[test]
fn word_index_phi_endpoints_cover_every_short_hit() {
    let index = WordIndex::default();
    let scheme = [7, 3, 0, 0];
    let mut excluded = 0;
    let mut present = 0;
    for raw in ["A", "A-C", "A-x-C", "A-[AC]-C", "C-x(1,2)-A", "A-C-A-C"] {
        let pattern = PhiPattern::compile(raw.as_bytes()).unwrap();
        assert_eq!(pattern.kind, PatternKind::OneWord);
        for n in 0u32..256 {
            let letters: Vec<u8> = (0..8).map(|bit| if n & (1 << bit) > 0 { 1 } else { 3 }).collect();
            index.record(n, scheme, |out| fill(&letters, out));
            let skip = index.excludes(n, scheme, |word| possible(&pattern, word));
            let hits = subject_hits(&pattern, &letters).unwrap();
            assert!(!skip || hits.is_empty());
            excluded += usize::from(skip);
            present += usize::from(!hits.is_empty());
        }
    }
    assert!(excluded > 0 && present > 0);
}
