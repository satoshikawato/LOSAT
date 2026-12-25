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

// The past-end predicate (`scan_reach`) at each edge: BLASTN's own data `[0, 4 * (L / 4 + 1))`,
// a frame's `[-1, n + 1)` with words wholly outside refused, the `zero_words` bounds, and the
// widened `r - l` of NCBI's `Int4` values.
#[test]
fn scan_reach_refuses_exactly_the_reads_past_the_letters() {
    let packed = ScanData::Packed { letters: 1000 };
    // L = 1000: 251 bytes, letters [0, 1004).
    assert_eq!(scan_reach(990, 1004, 11, packed), ScanReach::Own);
    assert_eq!(scan_reach(990, 1005, 11, packed), ScanReach::Past);
    assert_eq!(scan_reach(0, 500, 11, packed), ScanReach::Own);
    assert_eq!(scan_reach(-1_294_967_296, 1000, 11, packed), ScanReach::Past);
    // A range of W - 1 letters wholly past the sequence is not scanned.
    assert_eq!(scan_reach(2000, 2010, 11, packed), ScanReach::Own);
    // midpast (990, 1003): inside the last byte.
    assert_eq!(scan_reach(990, 1003, 4, packed), ScanReach::Own);
    let frame = ScanData::Residues {
        length: 332,
        zero_words: false,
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

// The cut of a kept range to `[0, length + 1)` of the sequence, in a chunk's coordinates.
#[test]
fn clip_to_residues_cuts_to_the_sentinels() {
    assert_eq!(clip_to_residues((-3, 100), 0, 332), (0, 100));
    assert_eq!(clip_to_residues((330, 334), 0, 332), (330, 333));
    assert_eq!(clip_to_residues((10, 20), 0, 332), (10, 20));
    // A chunk at 4,999,900 of a frame of 6,000,000 residues.
    assert_eq!(
        clip_to_residues((-5_000_000, 1_000_005), 4_999_900, 6_000_000),
        (-4_999_900, 1_000_001)
    );
}
