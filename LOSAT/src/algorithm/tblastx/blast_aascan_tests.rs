use super::*;
use crate::algorithm::tblastx::lookup::{build_ncbi_lookup, x_pv_ncbi_words, x_pv_words};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::config::ScoringMatrix;
use crate::stats::lookup_protein_params_ungapped;
use crate::utils::matrix::ncbistdaa;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:87-129
fn make_poly_a_query_frame() -> QueryFrame {
    QueryFrame {
        frame: 1,
        aa_seq: vec![
            0,
            ncbistdaa::A,
            ncbistdaa::A,
            ncbistdaa::A,
            ncbistdaa::A,
            ncbistdaa::A,
            ncbistdaa::A,
            0,
        ]
        .into(),
        aa_seq_nomask: None,
        aa_len: 6,
        orig_len: 6,
        seg_masks: Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:446-456
fn make_poly_a_lookup() -> BlastAaLookupTable {
    let ungapped = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let queries = vec![vec![make_poly_a_query_frame()]];
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2746-2748
    let (lookup, _) = build_ncbi_lookup(&queries, 0, &ungapped, true);
    lookup
}

// NCBI unit test (598d8ae6): c++/src/algo/blast/unit_tests/api/aascan_unit_test.cpp:288-326 ScanOffsetTest
#[test]
fn test_s_blast_aa_scan_subject_small_buffer_resumes_without_splitting_subject_offset() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 6];
    let seq_ranges = [(0, subject.len() as i32)];
    let mut offset_pairs = vec![OffsetPair::default(); 5];
    let array_size = i32::try_from(offset_pairs.len())
        .expect("NCBI BLAST offset pair array size must fit in Int4");
    let mut scan_range = [0, 0, subject.len() as i32 - lookup.word_length];

    let mut observed_subject_offsets = Vec::new();
    while scan_range[1] <= scan_range[2] {
        let hits = s_blast_aa_scan_subject(
            &lookup,
            &subject,
            &seq_ranges,
            &mut offset_pairs,
            array_size,
            &mut scan_range,
        );
        assert_eq!(hits, 4);

        let batch = &offset_pairs[..hits as usize];
        let expected_subject_offset = observed_subject_offsets.len() as u32;
        assert!(batch
            .iter()
            .all(|pair| pair.s_off == expected_subject_offset));
        assert_eq!(
            batch.iter().map(|pair| pair.q_off).collect::<Vec<_>>(),
            vec![0, 1, 2, 3]
        );
        observed_subject_offsets.push(expected_subject_offset);
    }

    assert_eq!(observed_subject_offsets, vec![0, 1, 2, 3]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58,
// c++/src/algo/blast/core/blast_aascan.c:75-123 and c++/src/algo/blast/api/seqsrc_seqdb.cpp:398-405
// The ranges of masks stored out of order, `[18, 21)` before `[6, 9)`: `[0, 18)`, `[21, 6)` (no
// word) and `[9, 30)`. The scan, resumed after each word of four hits, gives the words 0 to 15 and
// then 9 to 27: the subject offset falls, and `ScanOrder` takes every hit in that order.
#[test]
fn scan_order_takes_the_hits_of_ranges_out_of_order_as_the_scan_gives_them() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 30];
    let seq_ranges = [(0, 18), (21, 6), (9, 30)];
    let mut offset_pairs = vec![OffsetPair::default(); 5];
    let array_size = i32::try_from(offset_pairs.len())
        .expect("NCBI BLAST offset pair array size must fit in Int4");
    let mut scan_range = [0, seq_ranges[0].0, seq_ranges[0].1 - lookup.word_length];

    let mut subject_offsets = Vec::new();
    while scan_range[1] <= scan_range[2] {
        let hits = s_blast_aa_scan_subject(
            &lookup,
            &subject,
            &seq_ranges,
            &mut offset_pairs,
            array_size,
            &mut scan_range,
        );
        subject_offsets.extend(offset_pairs[..hits as usize].iter().map(|pair| pair.s_off));
    }

    let words: Vec<u32> = (0..=15).chain(9..=27).collect();
    let expected: Vec<u32> = words.iter().flat_map(|&s_off| [s_off; 4]).collect();
    assert_eq!(subject_offsets, expected);
    assert!(subject_offsets.windows(2).any(|pair| pair[1] < pair[0]));
    let mut order = ScanOrder::default();
    assert!(subject_offsets.iter().all(|&s_off| order.takes(
        &seq_ranges,
        lookup.word_length,
        s_off as i32
    )));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58 and
// c++/src/algo/blast/core/aa_ungapped.c:497-500
// A hit before the last one of its range, past the range's last word or in a range without a
// word is not in the scan's order; the first range, shorter than a word, has the word at its left.
#[test]
fn scan_order_refuses_hits_the_scan_cannot_give_next() {
    let ranges = [(0, 30)];
    let mut order = ScanOrder::default();
    assert!(order.takes(&ranges, 3, 5));
    assert!(order.takes(&ranges, 3, 5));
    assert!(!order.takes(&ranges, 3, 4));
    assert!(order.takes(&ranges, 3, 27));
    assert!(!ScanOrder::default().takes(&ranges, 3, 28));

    let ranges = [(0, 18), (21, 6), (9, 30)];
    let mut order = ScanOrder::default();
    assert!(order.takes(&ranges, 3, 15));
    assert!(order.takes(&ranges, 3, 9));
    assert!(!order.takes(&ranges, 3, 8));
    assert!(!order.takes(&ranges, 3, 5));
    assert!(!ScanOrder::default().takes(&[(0, 3), (21, 6)], 3, 21));

    let mut order = ScanOrder::default();
    assert!(order.takes(&[(5, 6), (10, 20)], 3, 5));
    assert!(!order.takes(&[(5, 6), (10, 20)], 3, 6));
    assert!(order.takes(&[(5, 6), (10, 20)], 3, 10));
}

#[test]
fn out_of_alphabet_residues_above_27_do_not_read_past_pv_or_backbone() {
    let lookup = make_poly_a_lookup();
    // The words of 0xFF letters have the index `mask`, past NCBI's presence vector, in the
    // entries `x_pv_words` adds for the masked words, whose bits are clear: no hit.
    assert!(
        (lookup.mask as usize) >> PV_ARRAY_BTS > lookup.backbone.len() >> PV_ARRAY_BTS,
        "the test word must lie past NCBI's presence vector"
    );
    let subject = vec![0xFFu8; 12];
    let seq_ranges = [(0, subject.len() as i32)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, subject.len() as i32 - lookup.word_length];
    let hits = s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
    assert_eq!(hits, 0);

    let mut one_range = [0, 0, subject.len() as i32 - lookup.word_length];
    let one_hits =
        s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 8, &mut one_range);
    assert_eq!(one_hits, 0);
}

#[test]
#[should_panic(expected = "array_size exceeds offset_pairs slice")]
fn scan_subject_rejects_array_size_larger_than_output_slice() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 6];
    let seq_ranges = [(0, 6)];
    let mut pairs = vec![OffsetPair::default(); 2];
    let mut range = [0, 0, 3];
    let _ = s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 5, &mut range);
}

#[test]
#[should_panic(expected = "subject scan range exceeds subject slice")]
fn scan_subject_one_range_rejects_range_past_subject_slice() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 4];
    let mut pairs = vec![OffsetPair::default(); 4];
    let mut range = [0, 0, 4];
    let _ = s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 4, &mut range);
}

/// A poly-A table with the presence bit of the first index past its backbone set (a broken
/// table), and the one-word subject of that index.
fn make_lookup_with_bit_past_backbone() -> (BlastAaLookupTable, Vec<u8>) {
    let mut lookup = make_poly_a_lookup();
    let index = lookup.backbone.len();
    assert!(
        index >> PV_ARRAY_BTS < lookup.pv.len(),
        "the bit must lie in the presence vector"
    );
    lookup.pv[index >> PV_ARRAY_BTS] |= 1u32 << (index & PV_ARRAY_MASK);
    let subject = word_of_index(&lookup, index);
    (lookup, subject)
}

#[test]
#[should_panic(expected = "set past the lookup backbone")]
fn scan_subject_stops_on_presence_bit_past_backbone() {
    let (lookup, subject) = make_lookup_with_bit_past_backbone();
    let seq_ranges = [(0, subject.len() as i32)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 0];
    let _ = s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
}

#[test]
#[should_panic(expected = "set past the lookup backbone")]
fn scan_subject_one_range_stops_on_presence_bit_past_backbone() {
    let (lookup, subject) = make_lookup_with_bit_past_backbone();
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 0];
    let _ = s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 8, &mut range);
}

/// The subject of one word: the letters of the lookup index `index`.
fn word_of_index(lookup: &BlastAaLookupTable, index: usize) -> Vec<u8> {
    let charsize = lookup.charsize as usize;
    let word_length = lookup.word_length as usize;
    let letter_mask = (1usize << charsize) - 1;
    (0..word_length)
        .map(|i| ((index >> (charsize * (word_length - 1 - i))) & letter_mask) as u8)
        .collect()
}

/// Whether the presence vector of `lookup` has the bit of the word `index` (a checked read).
fn presence_bit(lookup: &BlastAaLookupTable, index: usize) -> bool {
    lookup
        .pv
        .get(index >> PV_ARRAY_BTS)
        .is_some_and(|&bits| bits & (1u32 << (index & PV_ARRAY_MASK)) != 0)
}

#[test]
fn scans_find_a_hit_in_the_last_backbone_cell() {
    // The last cell of the backbone (28,540 cells for words of 3, not a multiple of 32): the
    // entry of its bit also holds the bits of words past the backbone.
    let mut lookup = make_poly_a_lookup();
    let index = lookup.backbone.len() - 1;
    assert_ne!(
        lookup.backbone.len() % 32,
        0,
        "the cell must share its entry with words past it"
    );
    lookup.pv[index >> PV_ARRAY_BTS] |= 1u32 << (index & PV_ARRAY_MASK);
    lookup.backbone[index].num_used = 1;
    lookup.backbone[index].entries[0] = 2;
    let subject = word_of_index(&lookup, index);

    let seq_ranges = [(0, subject.len() as i32)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 0];
    let hits = s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
    assert_eq!((hits, pairs[0].q_off, pairs[0].s_off), (1, 2, 0));

    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 0];
    let hits = s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 8, &mut range);
    assert_eq!((hits, pairs[0].q_off, pairs[0].s_off), (1, 2, 0));
}

#[test]
fn builders_size_the_presence_vector_to_the_mask() {
    // NCBI's `(backbone_size >> 5) + 1` entries end before the words of 3 letters the mask allows
    // (892 of 1,024 entries); the scans read the entry of every masked word unchecked.
    let lookup = make_poly_a_lookup();
    let mask = lookup.mask as usize;
    assert_eq!(lookup.pv.len(), x_pv_words(lookup.backbone.len(), mask));
    assert_eq!(lookup.pv.len(), (mask >> PV_ARRAY_BTS) + 1);
    assert!((lookup.backbone.len() >> PV_ARRAY_BTS) + 1 < lookup.pv.len());
    assert_eq!(x_pv_words(32, 31), 2, "NCBI's entries where they are more");
    // The readers of the whole vector read NCBI's entries only; they hold every set bit.
    let ncbi = lookup.x_backbone_pv();
    assert_eq!(ncbi.len(), x_pv_ncbi_words(lookup.backbone.len()));
    assert!(lookup.pv[ncbi.len()..].iter().all(|&word| word == 0));
    assert!(ncbi.iter().any(|&word| word != 0));
}

/// A poly-A table with its presence vector one entry short of the mask's words (a broken table).
fn make_lookup_with_short_pv() -> BlastAaLookupTable {
    let mut lookup = make_poly_a_lookup();
    lookup.pv.truncate((lookup.mask as usize) >> PV_ARRAY_BTS);
    lookup
}

#[test]
#[should_panic(expected = "does not cover the lookup mask")]
fn scan_subject_stops_on_a_presence_vector_short_of_the_mask() {
    let lookup = make_lookup_with_short_pv();
    let subject = vec![ncbistdaa::A; 6];
    let seq_ranges = [(0, 6)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 3];
    let _ = s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
}

#[test]
#[should_panic(expected = "does not cover the lookup mask")]
fn scan_subject_one_range_stops_on_a_presence_vector_short_of_the_mask() {
    let lookup = make_lookup_with_short_pv();
    let subject = vec![ncbistdaa::A; 6];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 3];
    let _ = s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 8, &mut range);
}

#[test]
fn scans_read_the_bits_and_cells_of_the_checked_reads() {
    // The scans' read of a word (`x_scan_words`) on every word the mask allows equals a checked
    // read of its bit, then of its cell, on the builder's presence vector and on a longer one.
    // Each cell holds its own index as its one hit, so the hit a word gives names the cell read.
    let mut lookup = make_poly_a_lookup();
    for (index, cell) in lookup.backbone.iter_mut().enumerate() {
        cell.num_used = 1;
        cell.entries[0] = index as i32;
    }
    let backbone_len = lookup.backbone.len();
    let mut pv = lookup.pv.clone();
    pv.resize(pv.len() + 3, 0);
    for (w, bits) in pv.iter_mut().enumerate() {
        *bits |= 0x8000_0001u32.rotate_left(w as u32);
        // The bits past the backbone (a broken table: `x_hit_cell` panics on them) stay clear.
        for b in 0..32 {
            if w * 32 + b >= backbone_len {
                *bits &= !(1u32 << b);
            }
        }
    }
    let builder = pv[..lookup.pv.len()].to_vec();
    for pv in [builder, pv] {
        lookup.pv = pv;
        for index in 0..=lookup.mask as usize {
            let want = presence_bit(&lookup, index)
                .then(|| x_hit_cell(&lookup.backbone, index).entries[0] as u32);
            let subject = word_of_index(&lookup, index);
            let seq_ranges = [(0, subject.len() as i32)];
            let mut pairs = vec![OffsetPair::default(); 4];
            let mut range = [0, 0, 0];
            let hits =
                s_blast_aa_scan_subject(&lookup, &subject, &seq_ranges, &mut pairs, 4, &mut range);
            assert_eq!((hits == 1).then_some(pairs[0].q_off), want, "word {index}");
            let mut pairs = vec![OffsetPair::default(); 4];
            let mut range = [0, 0, 0];
            let hits =
                s_blast_aa_scan_subject_one_range(&lookup, &subject, &mut pairs, 4, &mut range);
            assert_eq!(
                (hits == 1).then_some(pairs[0].q_off),
                want,
                "word {index}, one range"
            );
        }
    }
}

/// A poly-A table whose every backbone cell holds its own index as its one hit, with the bit of
/// every backbone cell set (none past it): the hit a word gives names the cell read.
fn make_lookup_of_every_cell() -> BlastAaLookupTable {
    let mut lookup = make_poly_a_lookup();
    for (index, cell) in lookup.backbone.iter_mut().enumerate() {
        cell.num_used = 1;
        cell.entries[0] = index as i32;
    }
    let backbone_len = lookup.backbone.len();
    for (w, bits) in lookup.pv.iter_mut().enumerate() {
        *bits = (0..32)
            .filter(|b| w * 32 + b < backbone_len)
            .fold(0, |bits, b| bits | 1u32 << b);
    }
    lookup
}

// No NCBI counterpart: no NCBI subject holds a letter code above 27; the scan of either cell
// width gives the reference scan's pairs and ranges for any bytes, also when the offset array
// stops it.
#[test]
fn scan_subject_cells_equals_the_reference_on_letters_past_the_alphabet() {
    let lookup = make_lookup_of_every_cell();
    let mut seed = 0x2545_f491_4f6c_dd1du64;
    let subject: Vec<u8> = (0..3_000)
        .map(|i| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            if i < 1_500 {
                28 + (seed % 228) as u8
            } else {
                (seed % 256) as u8
            }
        })
        .collect();
    let seq_ranges = [(0, subject.len() as i32)];
    let mut compared = 0;
    for array_size in [7, subject.len()] {
        let mut want_range = [0, 0, subject.len() as i32 - lookup.word_length];
        let mut got_range = want_range;
        loop {
            let mut want = vec![OffsetPair::default(); array_size];
            let mut got = vec![OffsetPair::default(); array_size];
            let a = array_size as i32;
            let n = s_blast_aa_scan_subject(
                &lookup,
                &subject,
                &seq_ranges,
                &mut want,
                a,
                &mut want_range,
            );
            let m = x_blast_aa_scan_subject_cells(
                &lookup,
                &subject,
                &seq_ranges,
                &mut got,
                a,
                &mut got_range,
            );
            let pairs = |p: &[OffsetPair]| p.iter().map(|p| (p.q_off, p.s_off)).collect::<Vec<_>>();
            assert_eq!(
                (m, pairs(&got[..m as usize]), got_range),
                (n, pairs(&want[..n as usize]), want_range),
                "array_size {array_size}"
            );
            compared += n as usize;
            if n == 0 {
                break;
            }
        }
    }
    assert!(compared > 1_000, "{compared} pairs compared");
}

#[test]
#[should_panic(expected = "subject scan range exceeds subject slice")]
fn scan_subject_cells_rejects_range_past_subject_slice() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 4];
    let seq_ranges = [(0, 6)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 3];
    let _ =
        x_blast_aa_scan_subject_cells(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
}

#[test]
#[should_panic(expected = "array_size exceeds offset_pairs slice")]
fn scan_subject_cells_rejects_array_size_larger_than_output_slice() {
    let lookup = make_poly_a_lookup();
    let subject = vec![ncbistdaa::A; 6];
    let seq_ranges = [(0, 6)];
    let mut pairs = vec![OffsetPair::default(); 2];
    let mut range = [0, 0, 3];
    let _ =
        x_blast_aa_scan_subject_cells(&lookup, &subject, &seq_ranges, &mut pairs, 5, &mut range);
}

#[test]
#[should_panic(expected = "set past the lookup backbone")]
fn scan_subject_cells_stops_on_presence_bit_past_backbone() {
    let (lookup, subject) = make_lookup_with_bit_past_backbone();
    let seq_ranges = [(0, subject.len() as i32)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 0];
    let _ =
        x_blast_aa_scan_subject_cells(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
}

#[test]
#[should_panic(expected = "does not cover the lookup mask")]
fn scan_subject_cells_stops_on_a_presence_vector_short_of_the_mask() {
    let lookup = make_lookup_with_short_pv();
    let subject = vec![ncbistdaa::A; 6];
    let seq_ranges = [(0, 6)];
    let mut pairs = vec![OffsetPair::default(); 8];
    let mut range = [0, 0, 3];
    let _ =
        x_blast_aa_scan_subject_cells(&lookup, &subject, &seq_ranges, &mut pairs, 8, &mut range);
}
