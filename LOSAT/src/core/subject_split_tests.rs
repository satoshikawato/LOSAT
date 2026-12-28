use super::*;

fn chunks(masks: &[(u32, u32)], length: usize) -> Vec<HardChunk> {
    chunks_of(masks, length, true)
}

fn chunks_of(masks: &[(u32, u32)], length: usize, nucleotide: bool) -> Vec<HardChunk> {
    let mut ranges = Vec::new();
    complement_masks(masks, length, &mut ranges);
    let mut split = HardSplitState::default();
    split.start(length, ranges, nucleotide);
    std::iter::from_fn(|| split.next_chunk(DBSEQ_CHUNK_OVERLAP)).collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, 579-584 (cited
// at `HardSplitState::next_chunk`)
// The fields that the refusals read: the "no chunking" branch of a chunk from 0 before a mask
// that runs to the end (after empty masks at 0 as well, review F1), the range of each chunk,
// and the overlap read past the list after the last range's chunk (a short last range, and the
// last full chunk of a long one, review F3).
#[test]
fn hard_chunks_name_their_range_and_the_overlap_read_past_the_list() {
    let found = chunks(&[(0, 0), (0, 0), (1000, 1200)], 1200);
    assert_eq!(found.len(), 3);
    assert_eq!((found[2].offset, found[2].length), (0, 1000));
    assert!(found[2].full_range && found[2].range == 2 && !found[2].overlap_past_list);
    let found = chunks(&[(1001, 1002)], 1200);
    assert_eq!(
        found
            .iter()
            .map(|c| (c.offset, c.length, c.residual, c.range, c.overlap_past_list))
            .collect::<Vec<_>>(),
        [(0, 1001, 0, 0, false), (1000, 200, 2, 1, true)]
    );
    let found = chunks(&[(1001, 1002)], 5_300_000);
    assert_eq!(
        found
            .iter()
            .map(|c| (c.offset, c.length, c.range, c.overlap, c.overlap_past_list))
            .collect::<Vec<_>>(),
        [
            (0, 1001, 0, 100, false),
            (1000, 5_000_000, 1, 100, false),
            (5_000_900, 299_100, 1, 100, true),
        ]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276, 578-584 (cited
// at `HardSplitState::next_chunk`)
// A protein program's chunks start at their hard range's left (`residual` 0), so the overlap
// that the merge after a chunk reads is the next range's left against that offset; the first
// mask running to the end takes the "no chunking" branch for the chunk before it.
#[test]
fn protein_chunks_start_at_their_range() {
    let found = chunks_of(&[(150, 190)], 400, false);
    assert_eq!(
        found
            .iter()
            .map(|c| (c.offset, c.length, c.residual, c.range, c.overlap))
            .collect::<Vec<_>>(),
        [(0, 150, 0, 0, 100), (190, 210, 0, 1, 100)]
    );
    assert!(!found[0].full_range && !found[1].full_range);
    let found = chunks_of(&[(300, 400)], 400, false);
    assert_eq!(found.len(), 1);
    assert!(found[0].full_range && found[0].length == 300);
    let found = chunks_of(&[(0, 400)], 400, false);
    assert_eq!(found.len(), 1);
    assert!(found[0].full_range && found[0].length == 0);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276 (cited at
// `HardSplitState::next_chunk`)
// Masks that overlap or nest, or are out of the order of their start (series NP, M4b-3b): the range
// between them runs back from the end of one mask to the start of the next, and its chunk's length
// is NCBI's `Int4` difference, negative (no letters); touching masks give a chunk of length 0. The
// chunks stop once the next range starts at the end, also where a later range would start before
// it.
#[test]
fn protein_chunks_of_overlapping_masks_have_signed_lengths() {
    let of = |masks: &[(u32, u32)], length: usize| {
        chunks_of(masks, length, false)
            .iter()
            .map(|c| (c.offset, c.length, c.letters()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        of(&[(40, 60), (55, 70)], 240),
        [(0, 40, 40), (60, -5, 0), (70, 170, 170)]
    );
    assert_eq!(
        of(&[(40, 100), (50, 60)], 240),
        [(0, 40, 40), (100, -50, 0), (60, 180, 180)]
    );
    assert_eq!(
        of(&[(40, 60), (60, 70)], 240),
        [(0, 40, 40), (60, 0, 0), (70, 170, 170)]
    );
    assert_eq!(of(&[(40, 240), (60, 100)], 240), [(0, 40, 40)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58 (cited at
// `masks_in_start_order`)
// Against the scan itself: the letters that a scan of the ranges of `complement_masks` reads, one
// after another, never go back where the masks are in the order of their start.
#[test]
fn a_scan_of_the_complement_goes_back_only_with_masks_out_of_order() {
    let scan_goes_back = |masks: &[(u32, u32)], length: usize| {
        let mut ranges = Vec::new();
        complement_masks(masks, length, &mut ranges);
        let read: Vec<i32> = ranges
            .iter()
            .flat_map(|&(left, right)| left..right)
            .collect();
        read.windows(2).any(|pair| pair[1] < pair[0])
    };
    // Apart, touching, overlapping, nested and equal starts; then out of order.
    let cases: [(&[(u32, u32)], bool); 9] = [
        (&[], true),
        (&[(0, 50)], true),
        (&[(10, 20), (20, 30)], true),
        (&[(10, 20), (15, 30)], true),
        (&[(10, 40), (15, 30)], true),
        (&[(10, 20), (10, 20), (10, 15)], true),
        (&[(20, 30), (0, 10)], false),
        (&[(0, 10), (20, 30), (5, 12)], false),
        (&[(40, 20), (45, 50)], false),
    ];
    for (masks, in_order) in cases {
        assert_eq!(masks_in_start_order(masks), in_order, "{masks:?}");
        assert_eq!(scan_goes_back(masks, 60), !in_order, "{masks:?}: the scan");
    }
    let mut seed = 0x2545_F491_4F6C_DD1Du64;
    let mut next = |bound: u32| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed % u64::from(bound)) as u32
    };
    let (mut in_order, mut back) = (0, 0);
    for case in 0..20_000 {
        let mut masks: Vec<(u32, u32)> = (0..next(6))
            .map(|_| {
                let start = next(61);
                (start, start + next(61 - start))
            })
            .collect();
        if case % 2 == 0 {
            masks.sort_by_key(|&(start, _)| start);
            assert!(masks_in_start_order(&masks), "{masks:?}");
        }
        let goes_back = scan_goes_back(&masks, 60);
        if masks_in_start_order(&masks) {
            assert!(!goes_back, "{masks:?}");
            in_order += 1;
        }
        back += usize::from(goes_back);
    }
    assert!(in_order > 10_000 && back > 2_000, "{in_order} {back}");
}

// The past-end predicate (`scan_reach`) at each edge: BLASTN's own data `[0, 4 * (L / 4 + 1))`,
// a frame's `[-1, n + 1)` with words wholly outside refused, the `zero_words` bounds, and the
// widened `r - l` of NCBI's `Int4` values.
#[test]
fn scan_reach_refuses_exactly_the_reads_past_the_letters() {
    let packed = ScanData::Packed {
        letters: 1000,
        lead: 0,
        past: 4,
    };
    // L = 1000: 251 bytes, letters [0, 1004).
    assert_eq!(scan_reach(990, 1004, 11, packed), ScanReach::Own);
    assert_eq!(scan_reach(990, 1005, 11, packed), ScanReach::Past);
    assert_eq!(scan_reach(0, 500, 11, packed), ScanReach::Own);
    assert_eq!(
        scan_reach(-1_294_967_296, 1000, 11, packed),
        ScanReach::Past
    );
    // A range of W - 1 letters wholly past the sequence is not scanned.
    assert_eq!(scan_reach(2000, 2010, 11, packed), ScanReach::Own);
    // midpast (990, 1003): inside the last byte.
    assert_eq!(scan_reach(990, 1003, 4, packed), ScanReach::Own);
    let frame = ScanData::Residues {
        length: 332,
        zero_words: false,
        readable: (i64::MIN, i64::MAX),
    };
    assert_eq!(scan_reach(-3, 100, 3, frame), ScanReach::Clipped);
    assert_eq!(scan_reach(-4, 100, 3, frame), ScanReach::Past);
    assert_eq!(scan_reach(100, 335, 3, frame), ScanReach::Clipped);
    assert_eq!(scan_reach(100, 336, 3, frame), ScanReach::Past);
    assert_eq!(scan_reach(100, 333, 3, frame), ScanReach::Own);
    assert_eq!(scan_reach(0, 333, 3, frame), ScanReach::Own);
    // TBLASTX midpast, frame +3 (n 332): (330, 334) is kept, cut.
    assert_eq!(scan_reach(330, 334, 3, frame), ScanReach::Clipped);
    let zero = ScanData::Residues {
        length: 332,
        zero_words: true,
        readable: (i64::MIN, i64::MAX),
    };
    assert_eq!(scan_reach(0, 333, 3, zero), ScanReach::Own);
    assert_eq!(scan_reach(0, 334, 3, zero), ScanReach::Past);
    assert_eq!(scan_reach(-1, 333, 3, zero), ScanReach::Past);
    // l 2e9, r -2e9: not scanned (no wrap of `r - l`).
    assert_eq!(
        scan_reach(2_000_000_000, -2_000_000_000, 3, frame),
        ScanReach::Own
    );
    assert_eq!(
        scan_reach(2_000_000_000, -2_000_000_000, 11, packed),
        ScanReach::Own
    );
}

// A BLASTN range that starts before the sequence is left to the query batches as far as `lead`.
#[test]
fn scan_reach_leaves_a_start_within_the_lead_to_the_batches() {
    let packed = |lead| ScanData::Packed {
        letters: 1000,
        lead,
        past: 4,
    };
    assert_eq!(scan_reach(-3, 1000, 11, packed(3)), ScanReach::Before);
    assert_eq!(scan_reach(-1, 1004, 11, packed(3)), ScanReach::Before);
    assert_eq!(scan_reach(-4, 1000, 11, packed(3)), ScanReach::Past);
    assert_eq!(scan_reach(-1, 1005, 11, packed(3)), ScanReach::Past);
    assert_eq!(scan_reach(-1, 1000, 11, packed(0)), ScanReach::Past);
    assert_eq!(scan_reach(0, 1000, 11, packed(3)), ScanReach::Own);
    // Shorter than a word: not scanned.
    assert_eq!(scan_reach(-3, 7, 11, packed(3)), ScanReach::Own);
}

// `-ungapped` with `-db_hard_mask`: kept to `L + 1` at every `L % 4`, refused from `L + 2`.
#[test]
fn scan_reach_of_unpacked_letters_ends_at_the_sentinel() {
    for letters in 1000..1004usize {
        let data = |unpacked: bool| ScanData::Packed {
            letters,
            lead: 0,
            past: if unpacked { 1 } else { 4 },
        };
        let end = letters as i64 + 1;
        assert_eq!(scan_reach(900, end, 11, data(true)), ScanReach::Own);
        assert_eq!(scan_reach(900, end + 1, 11, data(true)), ScanReach::Past);
        assert_eq!(scan_reach(900, 1004, 11, data(false)), ScanReach::Own);
    }
}

// The bytes that NCBI has set or mapped bound a range within the word past the sentinels.
#[test]
fn scan_reach_keeps_residues_in_the_readable_bytes() {
    let data = |readable| ScanData::Residues {
        length: 332,
        zero_words: false,
        readable,
    };
    let at_start = data((-1, i64::MAX));
    assert_eq!(scan_reach(-1, 332, 3, at_start), ScanReach::Clipped);
    assert_eq!(scan_reach(-2, 332, 3, at_start), ScanReach::Past);
    let at_end = data((i64::MIN, 334));
    assert_eq!(scan_reach(100, 334, 3, at_end), ScanReach::Clipped);
    assert_eq!(scan_reach(100, 335, 3, at_end), ScanReach::Past);
    // Further bytes do not widen the bound of the words.
    let wide = data((-100, 1000));
    assert_eq!(scan_reach(-4, 332, 3, wide), ScanReach::Past);
    assert_eq!(scan_reach(100, 336, 3, wide), ScanReach::Past);
}

// The letters left are those of `clip_to_residues`.
#[test]
fn clipped_letters_are_those_of_the_clip() {
    for range in [(331, 335), (-3, 100), (330, 334), (10, 20), (-2, 334)] {
        let (left, right) = clip_to_residues(range, 0, 332);
        assert_eq!(
            clipped_letters(i64::from(range.0), i64::from(range.1), 332),
            i64::from(right - left)
        );
    }
    assert_eq!(clipped_letters(331, 335, 332), 2);
}

// The clamp of the soft ranges: lefts into `[0, end]`, rights into `[-1, end]` of the sequence
// (`end` = `length + 1` for residues, `4 * (L / 4 + 1)` for BLASTN), in a chunk's coordinates.
#[test]
fn clip_to_residues_clamps_both_ends_to_the_sentinels() {
    assert_eq!(clip_to_residues((-3, 100), 0, 332), (0, 100));
    assert_eq!(clip_to_residues((330, 334), 0, 332), (330, 333));
    assert_eq!(clip_to_residues((10, 20), 0, 332), (10, 20));
    assert_eq!(clip_to_residues((0, 333), 0, 332), (0, 333));
    // Ranges that are not scanned stay so: a left past the end, a right below 0 (kept below 0),
    // and NCBI's `Int4` values of a mask past 2^31.
    assert_eq!(clip_to_residues((400, 10), 0, 332), (333, 10));
    assert_eq!(clip_to_residues((-100, -50), 0, 332), (0, -1));
    assert_eq!(clip_to_residues((5, -1_294_967_296), 0, 332), (5, -1));
    assert_eq!(
        clip_to_residues((2_000_000_000, -2_000_000_000), 0, 332),
        (333, -1)
    );
    // A chunk at 4,999,900 of a frame of 6,000,000 residues: the frame's first letter lies at
    // -4,999,900 of the chunk, its end sentinel at 1,000,100.
    assert_eq!(
        clip_to_residues((-5_000_000, 1_000_105), 4_999_900, 6_000_000),
        (-4_999_900, 1_000_101)
    );
    assert_eq!(
        clip_to_residues((-20, 1_000_005), 4_999_900, 6_000_000),
        (-20, 1_000_005)
    );
    assert_eq!(
        clip_to_residues((10, -6_000_000), 4_999_900, 6_000_000),
        (10, -4_999_901)
    );
}

#[test]
fn clip_to_packed_clamps_to_the_last_byte_s_letters() {
    // L = 1000: 251 bytes, letters [0, 1004).
    assert_eq!(clip_to_packed((990, 1003), 1000), (990, 1003));
    assert_eq!(clip_to_packed((990, 1004), 1000), (990, 1004));
    assert_eq!(clip_to_packed((1100, 1000), 1000), (1004, 1000));
    assert_eq!(clip_to_packed((0, -1_294_967_296), 1000), (0, -1));
    assert_eq!(
        clip_to_packed((2_000_000_000, -2_000_000_000), 1000),
        (1004, -1)
    );
    // An `i32` right at the end of a sequence whose last byte's letters pass `i32::MAX`.
    let longest = i32::MAX as usize;
    assert_eq!(clip_to_packed((0, i32::MAX), longest), (0, i32::MAX));
    assert_eq!(clip_to_packed((-1, i32::MIN), longest), (0, -1));
}

// The clamp leaves NCBI's choice of each chunk's soft ranges as it is (`right < start` skips, `left
// < end` takes; `translated_chunks::soft_chunk_scan_ranges`, the chunk model of
// `blastinput::db_mask::first_past_scan`): with the masks stored out of order on a chunked
// sequence, the first two ranges have rights below 0 and the second a left past the end. Their
// rights stay below 0, so the first chunk still skips both and scans (50, 100) and (200, ..); a
// right of 0 would stop the skip there, and the left past the end would end the chunk's ranges
// before (50, 100).
#[test]
fn the_clamp_keeps_each_chunk_s_soft_ranges() {
    use crate::algorithm::common::translated_chunks::soft_chunk_scan_ranges;
    let length = 6_000_000;
    let mut ranges = Vec::new();
    complement_masks(
        &[
            (3_000_000_000, 1_000_000_000),
            (3_000_000_000, 50),
            (100, 200),
        ],
        length,
        &mut ranges,
    );
    assert_eq!(
        ranges,
        [
            (0, -1_294_967_296),
            (1_000_000_000, -1_294_967_296),
            (50, 100),
            (200, 6_000_000)
        ]
    );
    let chunks = |ranges: &[(i32, i32)]| {
        soft_chunk_scan_ranges(ranges, length)
            .unwrap()
            .into_iter()
            .map(|(chunk, ranges)| (chunk.offset, ranges))
            .collect::<Vec<_>>()
    };
    let raw = chunks(&ranges);
    assert_eq!(
        raw,
        [
            (0, vec![(50, 100), (200, 5_000_000)]),
            (4_999_900, vec![(0, 1_000_100)])
        ]
    );
    let packed: Vec<_> = ranges
        .iter()
        .map(|&range| clip_to_packed(range, length))
        .collect();
    assert_eq!(chunks(&packed), raw);
    let residues: Vec<_> = ranges
        .iter()
        .map(|&range| clip_to_residues(range, 0, length))
        .collect();
    assert_eq!(chunks(&residues), raw);
}
