use super::*;

// The bounds on the appends leave the doubling of the record and of BLASTX's arena of chunks below
// `isize::MAX` bytes (a 32-bit target takes the `TooLarge` fallback instead of panicking), and are
// `i32::MAX` (the count-and-fill builders) and `u32::MAX` (the bucket fills) where `usize` has 64
// bits. The bucket fills' record and one query offset's appends, with the unfilled ends of BLASTX's
// chunks, keep the slices' and the chunks' `u32` offsets; the record fill's bound is the
// count-and-fill builders' on a 32-bit target (BLASTX's is below it by the chunks' ends).
#[test]
fn the_appends_bounds_keep_the_records_doubling_inside_isize() {
    for backbone_size in [0, 1, 15usize.pow(5) + 2, 1 << 20, 15usize.pow(6) + 1] {
        let chunks_ends = backbone_size.div_ceil(1 << X_BUCKET_SHIFT) * (X_BX_CHUNK as usize - 1);
        let bx_arena = x_max_bx_bucket_appends(backbone_size) + 2 * backbone_size + chunks_ends;
        for record in [
            x_max_appends(backbone_size) + 2 * backbone_size,
            x_max_bucket_appends(backbone_size) + 2 * backbone_size,
            bx_arena,
        ] {
            assert!(
                record * 2 * core::mem::size_of::<u32>() <= isize::MAX as usize,
                "{backbone_size}"
            );
        }
        assert!(
            x_max_bucket_appends(backbone_size) + 2 * backbone_size <= u32::MAX as usize,
            "{backbone_size}"
        );
        assert!(bx_arena <= u32::MAX as usize, "{backbone_size}");
        assert!(x_max_appends(backbone_size) + 2 * backbone_size <= i32::MAX as usize);
    }
    // The bucket fills' cells: two appends per query offset of their longest queries stay below
    // `i32::MAX` (`num_used`).
    const { assert!(2 * X_U16_LETTERS < 1 << 23) };
    assert!(!x_bucket_packs(1 << 22));
    const { assert!(2usize << 22 <= i32::MAX as usize) };
    let word_size_6 = 15usize.pow(6) + 1;
    let ends_6 = word_size_6.div_ceil(1024) * 63;
    #[cfg(target_pointer_width = "64")]
    {
        assert_eq!(x_max_appends(0), i32::MAX as usize);
        assert_eq!(x_max_bucket_appends(0), u32::MAX as usize);
        assert_eq!(
            x_max_bucket_appends(word_size_6),
            u32::MAX as usize - 2 * word_size_6
        );
        assert_eq!(
            x_max_bx_bucket_appends(word_size_6),
            u32::MAX as usize - 2 * word_size_6 - ends_6
        );
    }
    #[cfg(target_pointer_width = "32")]
    {
        assert_eq!(
            x_max_bucket_appends(word_size_6),
            x_max_appends(word_size_6)
        );
        assert_eq!(
            x_max_bx_bucket_appends(word_size_6),
            x_max_appends(word_size_6) - ends_6
        );
    }
}
use crate::utils::matrix::ncbistdaa;
use crate::utils::random_tests::Random;

// NCBISTDAA letters inside the 15-letter compressed alphabet and outside it (NULLB, X, U, *, O).
pub(super) const LETTERS: [u8; 23] = [
    1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 23, 27,
];
const OUTSIDE: [u8; 5] = [0, 21, 24, 25, 26];
pub(super) const FEW_LETTERS: [u8; 4] = [ncbistdaa::A, ncbistdaa::L, ncbistdaa::S, ncbistdaa::K];

// Item SC9i of line NP: `for_each_word_in` gives the cells of `for_each_word` whose last letter
// is in the range, each once (less the range's first cell), for word sizes 5 to 7, matrices of each kind, thresholds that
// make few and many neighbors (and 0: the word alone), words with letters outside the
// compressed alphabet, and every range of letters (all, none, one, any run).
#[test]
fn word_cells_of_a_range_of_last_letters_are_the_words_cells_there() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    let mut seen = [0usize; 3];
    for (word_size, matrix, thresholds) in [
        (5usize, ScoringMatrix::Blosum62, &[1100, 1930, 0][..]),
        (6, ScoringMatrix::Blosum62, &[1300, 2100][..]),
        (6, ScoringMatrix::Blosum45, &[1300, 2100][..]),
        (7, ScoringMatrix::Blosum62, &[1200, 2025][..]),
        (7, ScoringMatrix::Pam30, &[1200, 2025][..]),
    ] {
        let header = XHeader::new(word_size).expect("word size");
        let scores = matrix
            .score_matrix(header.alphabet)
            .expect("compressed matrix");
        let info = CompressedNeighborInfo::new(&scores, header.alphabet);
        let alphabet = header.alphabet as u32;
        let top = alphabet.pow(word_size as u32 - 1);
        for &threshold in thresholds {
            let words = XWords::new(&header, threshold, &scores, &info);
            for round in 0..60 {
                let letters: &[u8] = match round % 3 {
                    0 => &FEW_LETTERS,
                    1 => &LETTERS,
                    _ => &[
                        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 21, 24, 25,
                    ],
                };
                let word: Vec<u8> = (0..word_size)
                    .map(|_| letters[rng.below(letters.len())])
                    .collect();
                let mut all = Vec::new();
                words.for_each_word(&word[..], &mut all);
                let mut distinct = all.clone();
                distinct.sort_unstable();
                distinct.dedup();
                assert_eq!(distinct.len(), all.len(), "an offset appends a cell twice");
                let a = rng.below(alphabet as usize + 1) as u32;
                let b = rng.below(alphabet as usize + 1) as u32;
                let mut ranges = vec![0..alphabet, a..a, a.min(b)..a.max(b)];
                ranges.extend((0..alphabet).map(|letter| letter..letter + 1));
                for range in ranges {
                    let mut want: Vec<u32> = all
                        .iter()
                        .copied()
                        .filter(|cell| range.contains(&(cell / top)))
                        .map(|cell| cell - range.start * top)
                        .collect();
                    let mut got = Vec::new();
                    words.for_each_word_in(&word[..], &range, &mut got);
                    want.sort_unstable();
                    got.sort_unstable();
                    assert_eq!(
                        got, want,
                        "{matrix:?} word {word_size} threshold {threshold} word {word:?} letters {range:?}"
                    );
                    seen[usize::from(!want.is_empty())
                        + usize::from(want.len() == all.len() && !all.is_empty())] += 1;
                }
            }
        }
    }
    assert!(seen.iter().all(|&n| n > 100), "cases seen {seen:?}");
}

// Every matrix of NCBI's with a compressed matrix has a pair table for each compressed alphabet
// (its letters' sums fit the rows' i16); a row's merge gives the pairs in the order of the stable
// sort by sum, and `emit` the cells of the pairs of each key that a scan of the sorted pairs gives,
// at the ends of i32 too.
#[test]
fn pair_tables_hold_every_matrix() {
    for word_size in [5usize, 6, 7] {
        let header = XHeader::new(word_size).expect("word size");
        for matrix in ScoringMatrix::ALL {
            let Some(scores) = matrix.score_matrix(header.alphabet) else {
                assert_eq!(matrix, ScoringMatrix::Identity);
                continue;
            };
            let info = CompressedNeighborInfo::new(&scores, header.alphabet);
            let table = x_pair_table(&header, &info);
            let used = header.alphabet * header.alphabet;
            for a in LETTERS {
                for b in LETTERS {
                    let (a, b) = (usize::from(a), usize::from(b));
                    if usize::from(header.compress_table[a]) >= header.alphabet
                        || usize::from(header.compress_table[b]) >= header.alphabet
                    {
                        continue;
                    }
                    let row = table.row(a, b);
                    let mut want: Vec<(i32, u32)> = Vec::new();
                    for i in 0..header.alphabet {
                        for j in 0..header.alphabet {
                            want.push((
                                info.matrix_sorted[a][i] + info.matrix_sorted[b][j],
                                u32::from(info.matrix_sorted_char[a][i])
                                    + header.alphabet as u32
                                        * u32::from(info.matrix_sorted_char[b][j]),
                            ));
                        }
                    }
                    // The order of the stable sort by sum of the pairs in k order.
                    want.sort_by(|x, y| y.0.cmp(&x.0));
                    // Every group (the last makes the ones before it), then read as `emit`
                    // reads them.
                    row.make(X_PAIR_GROUPS - 1);
                    let mut got: Vec<(i32, u32)> = Vec::new();
                    for group in &row.groups {
                        let group = group.get().expect("made above");
                        for (&sum, &code) in group.sums.iter().zip(&group.codes) {
                            got.push((i32::from(sum), u32::from(code)));
                        }
                    }
                    assert_eq!(got[..used], want[..], "{matrix:?} pair ({a}, {b})");
                    assert!(got[used..]
                        .iter()
                        .all(|&(sum, code)| sum == i32::from(i16::MIN) && code == 0));
                    let mut keys = vec![
                        i32::MIN,
                        i32::MIN + 1,
                        -40_000,
                        -32_768,
                        -32_767,
                        32_767,
                        32_768,
                        40_000,
                        i32::MAX,
                    ];
                    for &(sum, _) in &want {
                        keys.extend([sum - 1, sum, sum + 1]);
                    }
                    for key in keys {
                        let scanned: Vec<u32> = want
                            .iter()
                            .filter(|&&(sum, _)| sum >= key)
                            .map(|&(_, code)| 7 + code * 3)
                            .collect();
                        let mut emitted = Vec::new();
                        row.emit(key, 7, 3, &mut emitted);
                        assert_eq!(emitted, scanned, "{matrix:?} ({a}, {b}) key {key}");
                    }
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1075-1121 and :1019-1053
// The reference of `paired_cells_are_the_loops_cells`: the cells to which `add_word_hits` adds the
// offset of `word`, sorted: the word's own where its score misses the threshold, and the leaves of
// `add_word_hits_core`'s recursion with its loop and break test at every position (`partial`: the
// index of the letters chosen, sum c[i] * A^i).
fn loops_cells(
    header: &XHeader,
    threshold: i32,
    matrix: &CompressedScoreMatrix,
    info: &CompressedNeighborInfo,
    word: &[u8],
) -> Vec<u32> {
    struct Core<'a> {
        alphabet: usize,
        threshold: i32,
        info: &'a CompressedNeighborInfo,
        word: &'a [u8],
        cells: Vec<u32>,
    }
    impl Core<'_> {
        fn add(&mut self, mut score: i32, current_pos: usize, partial: u32) {
            let info = self.info;
            let query_char = usize::from(self.word[current_pos]);
            score -= info.row_max[query_char];
            let scale = (self.alphabet as u32).pow(current_pos as u32);
            let scores = info.matrix_sorted[query_char].iter();
            let letters = scores.zip(&info.matrix_sorted_char[query_char]);
            for (&letter_score, &letter) in letters.take(self.alphabet) {
                if score + letter_score < self.threshold {
                    break;
                }
                let index = partial + u32::from(letter) * scale;
                if current_pos == self.word.len() - 1 {
                    self.cells.push(index);
                } else {
                    self.add(score + letter_score, current_pos + 1, index);
                }
            }
        }
    }
    let compressed = |residue: u8| usize::from(header.compress_table[usize::from(residue)]);
    if word
        .iter()
        .any(|&residue| compressed(residue) >= header.alphabet)
    {
        return Vec::new();
    }
    let mut core = Core {
        alphabet: header.alphabet,
        threshold,
        info,
        word,
        cells: Vec::new(),
    };
    let score = |residue: &u8| matrix[usize::from(*residue)][compressed(*residue)];
    if threshold == 0 || word.iter().map(score).sum::<i32>() < threshold {
        let own = word.iter().rev().fold(0u32, |index, &residue| {
            index * header.alphabet as u32 + compressed(residue) as u32
        });
        core.cells.push(own);
    }
    if threshold != 0 {
        let best = |residue: &u8| info.row_max[usize::from(*residue)];
        core.add(word.iter().map(best).sum(), 0, 0);
    }
    core.cells.sort_unstable();
    core.cells
}

// The cells of an offset with the pair table are those of the loops of `add_word_hits`
// (`for_each_word`, and `for_each_word_in` for runs of last letters: the parallel builder's waves,
// `neighbors_below_last`), each once, for word sizes 5 to 7, every matrix, thresholds from few
// neighbors to all words (i32::MIN: keys past i16), and words with letters outside the compressed
// alphabet.
#[test]
fn paired_cells_are_the_loops_cells() {
    let mut rng = Random::xorshift(0xbb67_ae85_84ca_a73b);
    let mut seen = [0usize; 2];
    for (word_size, thresholds) in [
        (
            5usize,
            &[i32::MIN, -1, 1, 700, 1100, 1600, 2100, 3000, 7000][..],
        ),
        (6, &[1100, 1600, 2100, 3000][..]),
        (7, &[1200, 2025, 3000][..]),
    ] {
        let header = XHeader::new(word_size).expect("word size");
        let alphabet = header.alphabet as u32;
        let top = alphabet.pow(word_size as u32 - 1);
        for matrix in ScoringMatrix::ALL {
            let Some(scores) = matrix.score_matrix(header.alphabet) else {
                continue;
            };
            let info = CompressedNeighborInfo::new(&scores, header.alphabet);
            for &threshold in thresholds {
                let paired = XWords::new(&header, threshold, &scores, &info);
                let rounds = if threshold <= 1 { 2 } else { 12 };
                for round in 0..rounds {
                    let letters: &[u8] = match round % 3 {
                        0 => &FEW_LETTERS,
                        1 => &LETTERS,
                        _ => &[
                            1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 21, 24,
                        ],
                    };
                    let word: Vec<u8> = (0..word_size)
                        .map(|_| letters[rng.below(letters.len())])
                        .collect();
                    let want = loops_cells(&header, threshold, &scores, &info, &word);
                    let mut got = Vec::new();
                    paired.for_each_word(&word[..], &mut got);
                    let mut distinct = got.clone();
                    distinct.sort_unstable();
                    distinct.dedup();
                    assert_eq!(distinct.len(), got.len(), "an offset appends a cell twice");
                    got.sort_unstable();
                    assert_eq!(
                        got, want,
                        "{matrix:?} word {word_size} threshold {threshold} word {word:?}"
                    );
                    seen[usize::from(!want.is_empty())] += 1;
                    // BLASTX's words of a length fixed by the instance (`[u8; W]`).
                    if word_size == 5 {
                        let fixed: [u8; 5] = word[..].try_into().expect("5 letters");
                        let mut fixed_got = Vec::new();
                        paired.for_each_word(&fixed, &mut fixed_got);
                        fixed_got.sort_unstable();
                        assert_eq!(fixed_got, want, "[u8; 5] word {word:?}");
                    }
                    let a = rng.below(alphabet as usize + 1) as u32;
                    let b = rng.below(alphabet as usize + 1) as u32;
                    // All words (threshold <= 1): the whole range and one letter's (keys
                    // past i16 in `neighbors_below_last`).
                    let mut ranges = vec![0..alphabet, a..(a + 1).min(alphabet)];
                    if threshold > 1 {
                        ranges.extend([a..a, a.min(b)..a.max(b)]);
                        ranges.extend((0..alphabet).map(|letter| letter..letter + 1));
                    }
                    for range in ranges {
                        // The cells of a last letter c are c * top .. (c + 1) * top.
                        let from = |letter: u32| want.partition_point(|&cell| cell < letter * top);
                        let want: Vec<u32> = want[from(range.start)..from(range.end)]
                            .iter()
                            .map(|&cell| cell - range.start * top)
                            .collect();
                        let mut got = Vec::new();
                        paired.for_each_word_in(&word[..], &range, &mut got);
                        got.sort_unstable();
                        assert_eq!(
                            got, want,
                            "{matrix:?} word {word_size} threshold {threshold} word {word:?} letters {range:?}"
                        );
                    }
                }
            }
        }
    }
    assert!(seen.iter().all(|&n| n > 50), "cases seen {seen:?}");
}

fn flat_table(build: Option<XFlatBuild>) -> XFlatCompressedLookup {
    match build.expect("word size 5") {
        XFlatBuild::Table(table) => table,
        XFlatBuild::TooLarge => panic!("too large"),
        XFlatBuild::OutOfMemory => panic!("out of memory"),
    }
}

// The reference's rounds of `scan_subject` over a subject's one range (`blastp_for_each_offset_pair`
// in two-hit mode), with an array of `array_size` pairs: the hits in order and the rounds.
fn rounds<F>(
    word_length: i32,
    subject_length: usize,
    array_size: usize,
    mut scan: F,
) -> (Vec<(u32, u32)>, usize)
where
    F: FnMut(&[(i32, i32)], &mut [OffsetPair], i32, &mut [i32; 3]) -> i32,
{
    let seq_ranges = [(0, subject_length as i32)];
    let mut scan_range = [0, seq_ranges[0].0, seq_ranges[0].1 - word_length];
    if scan_range[2] < scan_range[1] {
        scan_range[2] = scan_range[1];
    }
    let mut offset_pairs = vec![OffsetPair::default(); array_size];
    let mut hits = Vec::new();
    let mut count = 0;
    while scan_range[1] <= scan_range[2] {
        let n = scan(
            &seq_ranges,
            &mut offset_pairs,
            array_size as i32,
            &mut scan_range,
        );
        hits.extend(
            offset_pairs[..n as usize]
                .iter()
                .map(|pair| (pair.s_off, pair.q_off)),
        );
        count += 1;
    }
    (hits, count)
}

fn random_subject(rng: &mut Random, length: usize, outside_one_in: usize) -> Vec<u8> {
    let mut subject: Vec<u8> = (0..length)
        .map(|_| {
            if outside_one_in != 0 && rng.below(outside_one_in) == 0 {
                OUTSIDE[rng.below(OUTSIDE.len())]
            } else {
                LETTERS[rng.below(LETTERS.len())]
            }
        })
        .collect();
    subject.push(0);
    subject
}

// `x_to_scan_order` puts o_k at `x_emission_position(k, n)` for cells of 0 to 300 offsets, of
// both offset types of the tables (`i32`, `u16`).
#[test]
fn scan_order_in_place_is_the_emission_positions() {
    for n in 0..=300u32 {
        let mut expected = vec![u32::MAX; n as usize];
        for k in 0..n {
            expected[x_emission_position(k, n) as usize] = k;
        }
        let mut cell: Vec<i32> = (0..n as i32).collect();
        x_to_scan_order(&mut cell);
        assert!(
            cell.iter().map(|&v| v as u32).eq(expected.iter().copied()),
            "n {n}"
        );
        let mut narrow: Vec<u16> = (0..n as u16).collect();
        x_to_scan_order(&mut narrow);
        assert!(
            narrow
                .iter()
                .map(|&v| u32::from(v))
                .eq(expected.iter().copied()),
            "u16 n {n}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:825-841
// The permutation for cells of 1 to 40 offsets: the reference's scan order of a cell
// (`query_offsets_in_scan_order`, and the hits of the reference's `scan_subject` over a subject
// with every word once) puts the offset of rank k at `x_emission_position(k, n)`, which is a
// permutation of 0..n; the reference's overflow cells number none for at most 5 offsets, else n / 4.
#[test]
fn emission_positions_are_the_reference_scan_order_for_one_to_forty_offsets() {
    let mut rng = Random::xorshift(0x9e37_79b9_7f4a_7c15);
    let mut lookup = BlastCompressedAaLookupTable::new(5, 0.0).expect("compressed lookup");
    let mut subject = Vec::new();
    let mut expected_hits = Vec::new();
    for n in 1..=40u32 {
        let (word, index) = loop {
            let word: Vec<u8> = (0..5).map(|_| LETTERS[rng.below(LETTERS.len())]).collect();
            let encoded: Vec<u8> = word
                .iter()
                .map(|&letter| lookup.compress_table[letter as usize])
                .collect();
            let index = compute_encoded_compressed_index(5, &encoded, 15);
            if lookup.backbone[index].num_used == 0 {
                break (word, index);
            }
        };
        let cells_before = lookup.overflow_cells.len();
        for k in 0..n {
            lookup.add_word_hit(index, (1000 * n + k) as i32);
        }
        let cells = lookup.overflow_cells.len() - cells_before;
        assert_eq!(cells, if n <= 5 { 0 } else { n as usize / 4 }, "n {n}");
        let mut expected = vec![-1i32; n as usize];
        for k in 0..n {
            let position = x_emission_position(k, n) as usize;
            assert_eq!(expected[position], -1, "n {n}: position {position} twice");
            expected[position] = (1000 * n + k) as i32;
        }
        assert_eq!(lookup.query_offsets_in_scan_order(index), expected, "n {n}");
        let s = subject.len() as u32;
        expected_hits.extend(expected.iter().map(|&q| (s, q as u32)));
        subject.extend_from_slice(&word);
        subject.push(OUTSIDE[rng.below(OUTSIDE.len())]);
    }
    lookup.finalize();
    let length = subject.len();
    subject.push(0);
    for array_size in [40, 41, 77, 4096 + 40] {
        let (hits, _) = rounds(5, length, array_size, |ranges, pairs, size, range| {
            lookup.scan_subject(&subject, ranges, pairs, size, range)
        });
        assert_eq!(hits, expected_hits, "array {array_size}");
    }
}

// Queries of `lengths` letters from `letters`, concatenated as BLASTP's lookup query (each query
// followed by a sentinel). Each query has one lookup segment, or `masked` gaps (SEG-masked runs)
// that cut it into several.
pub(super) fn queries(
    rng: &mut Random,
    lengths: &[usize],
    letters: &[u8],
    masked: usize,
) -> (Vec<u8>, Vec<(i32, i32)>, Vec<usize>) {
    let mut query = Vec::new();
    let mut locations = Vec::new();
    // The first segment of each query.
    let mut first = Vec::new();
    for &length in lengths {
        let left = query.len() as i32;
        for _ in 0..length {
            query.push(letters[rng.below(letters.len())]);
        }
        first.push(locations.len());
        let mut from = left;
        let end = left + length as i32 - 1;
        for _ in 0..masked {
            if end - from < 30 {
                break;
            }
            let gap = from + 5 + rng.below((end - from - 20) as usize) as i32;
            let gap_end = (gap + 1 + rng.below(12_i32)).min(end);
            if gap > from {
                locations.push((from, gap - 1));
            }
            from = gap_end + 1;
        }
        if from <= end {
            locations.push((from, end));
        }
        query.push(0);
    }
    first.push(locations.len());
    (query, locations, first)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175
// Random queries (few letters and low thresholds, so that cells overflow; all letters with letters
// outside the compressed alphabet), SEG-masked runs (several segments per query), several queries
// in one batch, threshold 0 (the words themselves only): the flat table is the reference's, cell
// by cell in scan order, with the same PV array and header.
#[test]
fn flat_table_equals_reference_on_random_queries() {
    let mut rng = Random::xorshift(0xbb67_ae85_84ca_a73b);
    let mut overflow_seen = false;
    for round in 0..10 {
        let (letters, threshold): (&[u8], i32) = match round % 5 {
            0 => (&FEW_LETTERS[..], 1100),
            1 => (&FEW_LETTERS[..], 1600),
            2 => (&LETTERS[..], 1100),
            3 => (&[1u8, 11, 17, 21, 24, 10, 3][..], 2000),
            _ => (&FEW_LETTERS[..], 0),
        };
        let lengths: Vec<usize> = (0..2 + rng.below(5)).map(|_| 1 + rng.below(300)).collect();
        let (query, locations, _) = queries(&mut rng, &lengths, letters, round % 3);
        let reference = try_build_blosum62_compressed_lookup(5, threshold, &query, &locations)
            .map(Result::unwrap)
            .expect("word size 5");
        let flat = flat_table(x_try_build_flat_compressed_lookup(
            5, threshold, &query, &locations,
        ));
        x_assert_same_compressed_table(&flat, &reference);
        overflow_seen |= reference.longest_chain > 5;
    }
    assert!(overflow_seen, "cells with overflow lists");
    // No words at all (every segment shorter than a word).
    let (query, locations, _) = queries(&mut rng, &[3, 4, 2], &FEW_LETTERS, 0);
    let reference = try_build_blosum62_compressed_lookup(5, 1100, &query, &locations)
        .map(Result::unwrap)
        .expect("word size 5");
    let flat = flat_table(x_try_build_flat_compressed_lookup(
        5, 1100, &query, &locations,
    ));
    x_assert_same_compressed_table(&flat, &reference);
    assert!(flat.hits.is_empty() && flat.longest_chain == 0);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310
// Every search matrix but IDENTITY at word size 5 (BLOSUM45 also at 6, PAM30 at 7), random queries
// in one batch, the word sizes' thresholds and lower ones: the bucket fill (every word size since
// line RG item X-bxmem-r, the PV array at the shift `finalize` chooses) and the count-and-fill
// builder of the matrix's words build the reference table of those words
// (`try_build_compressed_lookup`), and `x_tbn_build_compressed_lookup_of` takes them.
#[test]
fn flat_tables_of_each_matrix_are_its_reference_tables() {
    let mut rng = Random::xorshift(0x3c6e_f372_fe94_f82b);
    let (mut built_seen, mut larger_shift_seen) = (0, false);
    for matrix in ScoringMatrix::ALL {
        if matrix == ScoringMatrix::Identity {
            assert!(x_try_build_flat_of(matrix, 5, 1100, &[], &[], 1).is_none());
            continue;
        }
        // Word sizes 6 and 7 (backbones of 15^6 and 10^7 cells) with two matrices only.
        let larger: &[(usize, &[i32])] = match matrix {
            ScoringMatrix::Blosum45 => &[(6, &[2100, 1300])],
            ScoringMatrix::Pam30 => &[(7, &[2025, 1200])],
            _ => &[],
        };
        for &(word, thresholds) in [(5usize, &[1930, 1600, 1100, 0][..])].iter().chain(larger) {
            for &threshold in thresholds {
                let lengths: Vec<usize> =
                    (0..2 + rng.below(4)).map(|_| 8 + rng.below(250)).collect();
                let letters: &[u8] = if rng.below(2) == 0 {
                    &FEW_LETTERS
                } else {
                    &LETTERS
                };
                let (query, locations, _) = queries(&mut rng, &lengths, letters, 1);
                let what = format!("{matrix:?} word {word} threshold {threshold}");
                let reference =
                    try_build_compressed_lookup(matrix, word, threshold, &query, &locations)
                        .map(Result::unwrap)
                        .expect("word size");
                let counted =
                    x_try_build_flat_of(matrix, word, threshold, &query, &locations, X_COUNT_CHUNK);
                let Some(XFlatBuild::Table(flat)) = counted else {
                    panic!("{what}: no flat table")
                };
                x_assert_same_compressed_table(&flat, &reference);
                built_seen += 1;
                let XBucketBuild::Built(Some(XFlatBuild::Table(flat))) = x_buckets_of(
                    matrix,
                    word,
                    threshold,
                    &query,
                    &locations,
                    XRecordFill::default(),
                ) else {
                    panic!("{what}: no bucket table")
                };
                x_assert_same_compressed_table(&flat, &reference);
                larger_shift_seen |= flat.pv_array_bts > PV_ARRAY_BTS as i32;
                let Some(Ok(XCompressedLookup::Flat(flat))) = x_tbn_build_compressed_lookup_of(
                    matrix, word, threshold, &query, &locations, 1,
                ) else {
                    panic!("{what}: no flat table")
                };
                x_assert_same_compressed_table(&flat, &reference);
            }
        }
    }
    assert!(built_seen > 0, "{built_seen}");
    assert!(larger_shift_seen, "a PV shift above PV_ARRAY_BTS");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:787-849 (module header)
// The bucket fill (LOSAT_X_BPFFILL): on random queries (few letters and low thresholds, so that
// cells overflow; letters outside the compressed alphabet), SEG-masked runs, several queries in
// one batch and threshold 0, it builds the count-and-fill builder's table field by field and slot
// by slot; a query of 2^22 letters or more does not fit its packed appends.
#[test]
fn x_bucket_fill_is_the_count_and_fill_build() {
    let mut rng = Random::xorshift(0x5be0_cd19_137e_2179);
    let (mut built, mut overflow_seen) = (0usize, false);
    for round in 0..24 {
        let (letters, threshold): (&[u8], i32) = match round % 5 {
            0 => (&FEW_LETTERS[..], 1100),
            1 => (&FEW_LETTERS[..], 1600),
            2 => (&LETTERS[..], 1100),
            3 => (&[1u8, 11, 17, 21, 24, 10, 3][..], 2000),
            _ => (&FEW_LETTERS[..], 0),
        };
        let lengths: Vec<usize> = (0..2 + rng.below(5)).map(|_| 1 + rng.below(400)).collect();
        let (query, locations, _) = queries(&mut rng, &lengths, letters, round % 3);
        let want = x_try_build_flat_in_chunks(5, threshold, &query, &locations, X_COUNT_CHUNK, 0);
        let got = x_try_build_flat_by_buckets(5, threshold, &query, &locations, 0);
        let (XBucketBuild::Built(Some(XFlatBuild::Table(got))), Some(XFlatBuild::Table(want))) =
            (got, want)
        else {
            panic!("round {round}: not two tables");
        };
        x_assert_same_flat_tables(&got, &want);
        overflow_seen |= want.longest_chain > 5;
        built += 1;
    }
    assert!(built > 0 && overflow_seen);
    // Offsets up to 2^22 - 1 (bit 31 of the packed append set): a query of 2^22 - 1 letters
    // with one segment at its end; a query of 2^22 letters is declined. Word sizes 6 and 7 (line RG
    // item X-bxmem-r): the count-and-fill builder's table, whose PV shift depends on the counts
    // (larger than `PV_ARRAY_BTS` with under 1 % of the cells used).
    let length = (1usize << 22) - 1;
    let mut query: Vec<u8> = (0..length)
        .map(|_| FEW_LETTERS[rng.below(FEW_LETTERS.len())])
        .collect();
    let locations = [(length as i32 - 400, length as i32 - 1)];
    let want = x_try_build_flat_in_chunks(5, 1100, &query, &locations, X_COUNT_CHUNK, 0);
    let got = x_try_build_flat_by_buckets(5, 1100, &query, &locations, 0);
    let (XBucketBuild::Built(Some(XFlatBuild::Table(got))), Some(XFlatBuild::Table(want))) =
        (got, want)
    else {
        panic!("2^22 - 1 letters: not two tables");
    };
    assert!(got.hits.iter().any(|&offset| offset >= 1 << 21));
    x_assert_same_flat_tables(&got, &want);
    query.push(FEW_LETTERS[0]);
    let got = x_try_build_flat_by_buckets(5, 1100, &query, &locations, 0);
    assert!(matches!(got, XBucketBuild::Declined), "2^22 letters");
    let mut shifts = Vec::new();
    for (word, length, threshold) in [(6, 1000, 1100), (7, 1000, 1100), (6, 30, 1600)] {
        let what = format!("word size {word}, {length} letters, threshold {threshold}");
        let segment = [(0, length as i32 - 1)];
        let want = x_try_build_flat_in_chunks(
            word,
            threshold,
            &query[..length],
            &segment,
            X_COUNT_CHUNK,
            0,
        );
        let got = x_try_build_flat_by_buckets(word, threshold, &query[..length], &segment, 0);
        let (XBucketBuild::Built(Some(XFlatBuild::Table(got))), Some(XFlatBuild::Table(want))) =
            (got, want)
        else {
            panic!("{what}: not two tables");
        };
        x_assert_same_flat_tables_as(&what, &got, &want);
        shifts.push(want.pv_array_bts);
    }
    assert!(
        shifts.iter().any(|&shift| shift > PV_ARRAY_BTS as i32),
        "PV shifts {shifts:?}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:759-768 (module header,
// "The bucket fill")
// Line RG item X-bxmem: one table of all the segments (a BLASTX or TBLASTN batch's): both bucket
// fills (`i32`, the record fill; `u16`, BLASTX's chunks) and the count-and-fill builder build the
// reference's table slot for slot. A table of 16 million appends, whose overflow cells fill more
// than one of NCBI's banks (`compressed_list_get_new_cell`, approved exception Q-BANK), takes more
// than one block of the `i32` fill's record (`XRecord`) and is the count-and-fill builder's table
// and the reference's.
#[test]
fn the_bucket_fills_build_a_batchs_reference_table() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    for (length, threshold, letters, masked) in [
        (400usize, 1100, &LETTERS[..], 0usize),
        (900, 1600, &FEW_LETTERS[..], 2),
        (250, 1100, &FEW_LETTERS[..], 0),
        (1_200, 1100, &LETTERS[..], 3),
    ] {
        let (query, locations, _) = queries(&mut rng, &[length], letters, masked);
        let what = format!("{length} letters");
        let want = try_build_blosum62_compressed_lookup(5, threshold, &query, &locations)
            .map(Result::unwrap)
            .expect("word size 5");
        assert!(want.overflow_cells.len() > 1, "{what}: overflow cells");
        let counted =
            x_try_build_flat_in_chunks(5, threshold, &query, &locations, X_COUNT_CHUNK, 0);
        let record = x_try_build_flat_by_buckets(5, threshold, &query, &locations, 0);
        let chunks = x_bx_buckets_unpooled::<5>(threshold, &query, &locations, 1);
        let (
            Some(XFlatBuild::Table(a)),
            XBucketBuild::Built(Some(XFlatBuild::Table(b))),
            XBucketBuild::Built(Some(XFlatBuild::Table(c))),
        ) = (counted, record, chunks)
        else {
            panic!("{what}: the builders' outcomes differ")
        };
        x_assert_same_compressed_table(&a, &want);
        x_assert_same_flat_tables(&b, &a);
        assert_eq!(c.starts, a.starts, "{what}: u16 starts");
        assert!(
            c.hits
                .iter()
                .map(|&q| q.offset())
                .eq(a.hits.iter().map(|&q| q.offset())),
            "{what}: u16 hits"
        );
        assert_eq!(c.pv, a.pv, "{what}: u16 pv");
        assert_eq!(c.longest_chain, a.longest_chain, "{what}");
    }
    // More appends than one block of the record holds.
    let (query, locations, _) = queries(&mut rng, &[4_000], &LETTERS, 0);
    let want = flat_table(x_try_build_flat_in_chunks(
        5,
        1100,
        &query,
        &locations,
        X_COUNT_CHUNK,
        0,
    ));
    let hits = *want.starts.last().expect("the number of hits") as usize;
    assert!(hits > X_RECORD_BLOCK + hits / 64, "{hits} appends");
    let XBucketBuild::Built(Some(XFlatBuild::Table(got))) =
        x_try_build_flat_by_buckets(5, 1100, &query, &locations, 0)
    else {
        panic!("the record fill builds this table");
    };
    x_assert_same_flat_tables(&got, &want);
    let reference = try_build_blosum62_compressed_lookup(5, 1100, &query, &locations)
        .map(Result::unwrap)
        .expect("word size 5");
    assert!(
        reference.overflow_cells.len() > COMPRESSED_OVERFLOW_CELLS_IN_BANK,
        "{} overflow cells",
        reference.overflow_cells.len()
    );
    x_assert_same_compressed_table(&want, &reference);
}

// The blocks the partition has freed on this thread (`XRecord::read_end`; the reads below are
// serial).
fn x_record_blocks_freed() -> usize {
    X_RECORD_BLOCKS_FREED.with(std::cell::Cell::get)
}

// No NCBI counterpart: line RG-X 85, the partition's run items (`XReadRecord`, `XRunRead`). Reads
// entries `start..end` of `record` as one run item does, in reads of `chunk` entries from the last
// to the first, checks that entry i is the one written (`i`), and where this was the record's last
// run ends the record as the item that reads it does (`x_read_record_end`, its first block kept
// whatever its size).
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn x_read_run<const BLOCK: usize>(
    record: &XReadRecord<BLOCK>,
    (start, end): (usize, usize),
    chunk: usize,
    debt: Option<&XHitsDebt>,
) -> Option<XFirst> {
    let mut read = record.run_read::<false>(end, x_read_page_bytes(), debt);
    let mut got = Vec::with_capacity(end - start);
    let mut left = end - start;
    while left > 0 {
        let n = chunk.min(left);
        read.pop(n, |entry| got.push(entry));
        left -= n;
    }
    assert_eq!(read.finish(), start, "the run reads down to its start");
    got.reverse();
    assert!(
        got.iter().copied().eq(start as u32..end as u32),
        "entries {start}..{end}: an entry read is not the one written"
    );
    let pool: XRecordPool<BLOCK> = Mutex::new(Vec::new());
    record
        .run_done()
        .then(|| x_read_record_end::<BLOCK, false>(record, &pool, usize::MAX))
        .flatten()
}

// No NCBI counterpart: a record of `BLOCK`-entry blocks holding entries `0..n` (entry i = i),
// ready for `runs` run items (`XReadRecord::new`, the last wave).
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn x_record_of<const BLOCK: usize>(
    n: usize,
    runs: usize,
    debt: Option<&XHitsDebt>,
) -> XReadRecord<BLOCK> {
    let mut record = XRecord::<BLOCK>::new(BLOCK);
    for index in 0..n as u32 {
        record.one(index);
    }
    XReadRecord::new::<false>(record, Vec::new(), runs, debt)
}

// No NCBI counterpart: memory only (line RG item X-bxmem, review 1 point 4, review 2 point 6; line
// RG-X 85). The record of the appends in blocks of 8 entries keeps them in order (each block holds
// at most 8), and the partition's run items, each a range of query offsets' appends read from the
// last to the first in reads that may span blocks, in any order, read every entry as written; the
// record's end frees each block but the first, on the thread that read its last run, and leaves the
// first emptied.
#[test]
fn the_record_read_by_runs_frees_each_block_but_the_first() {
    let mut rng = Random::xorshift(0x510e_527f_ade6_82d1);
    let mut record = XRecord::<8>::new(0);
    let (mut made, mut offsets) = (Vec::new(), Vec::new());
    for _ in 0..300 {
        let before = made.len();
        for _ in 0..rng.below(4) {
            let partial = 16 * made.len() as u32;
            let codes: Vec<u8> = (0..rng.below(7) as u8).collect();
            record.many_coded(partial, 1, &codes);
            made.extend(codes.iter().map(|&code| partial + u32::from(code)));
        }
        if rng.below(2) == 0 {
            let index = 16 * made.len() as u32 + 7;
            record.one(index);
            made.push(index);
        }
        if made.len() > before {
            offsets.push(made.len() - before);
        }
    }
    assert_eq!(record.len(), made.len());
    assert_eq!(record.blocks().flatten().copied().collect::<Vec<_>>(), made);
    assert!(record.full.len() > 20, "{} blocks", record.full.len() + 1);
    assert!(record.blocks().all(|block| block.len() <= 8));
    let made_blocks = record.full.len() + 1;
    // Runs of 1 to 6 offsets, read in a shuffled order, one read per offset.
    let mut runs: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut at = 0;
    let mut i = 0;
    while i < offsets.len() {
        let take = (1 + rng.below(6)).min(offsets.len() - i);
        runs.push((at, offsets[i..i + take].to_vec()));
        at += offsets[i..i + take].iter().sum::<usize>();
        i += take;
    }
    for k in (1..runs.len()).rev() {
        runs.swap(k, rng.below(k + 1));
    }
    let freed_before = x_record_blocks_freed();
    let read = XReadRecord::new::<false>(record, Vec::new(), runs.len(), None);
    let mut first = None;
    for (r, (start, run)) in runs.iter().enumerate() {
        let end = start + run.iter().sum::<usize>();
        let mut reader = read.run_read::<false>(end, x_read_page_bytes(), None);
        let mut got = Vec::new();
        for &n in run.iter().rev() {
            reader.pop(n, |entry| got.push(entry));
        }
        assert_eq!(reader.finish(), *start);
        got.reverse();
        assert_eq!(got, made[*start..end], "run {r}");
        // No block is freed before the record's last run is read.
        let last = read.run_done();
        assert_eq!(last, r + 1 == runs.len());
        if !last {
            assert_eq!(x_record_blocks_freed(), freed_before, "run {r}");
        } else {
            let pool: XRecordPool<8> = Mutex::new(Vec::new());
            first = x_read_record_end::<8, false>(&read, &pool, usize::MAX);
        }
    }
    assert_eq!(x_record_blocks_freed() - freed_before, made_blocks - 1);
    let (first, _) = first.expect("the first block kept");
    assert!(first.is_empty() && first.capacity() <= 8);
}

// The pages of `[ptr, ptr + bytes)` that are resident (the present bit of `/proc/self/pagemap`).
#[cfg(all(target_os = "linux", target_env = "gnu"))]
pub(super) fn x_resident_pages(ptr: *const u32, bytes: usize) -> usize {
    use std::io::{Read, Seek, SeekFrom};
    let page = rustix::param::page_size();
    let first = ptr as usize / page;
    let last = (ptr as usize + bytes).div_ceil(page);
    let mut file = std::fs::File::open("/proc/self/pagemap").expect("pagemap");
    file.seek(SeekFrom::Start(first as u64 * 8)).expect("seek");
    let mut raw = vec![0u8; (last - first) * 8];
    file.read_exact(&mut raw).expect("read");
    raw.chunks_exact(8)
        .filter(|entry| entry[7] & 0x80 != 0)
        .count()
}

// No NCBI counterpart: memory only (line RG item X-bxmem-r; line RG-X 85). A run item's backward
// read of a record that is one mapped block (`XRunRead`, no hits account) returns the pages it has
// read (`XReadPages`), so that the record left and the hits written hold one append each; the
// entries not read yet stay as they were.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn the_partition_returns_the_pages_of_a_record_it_has_read() {
    const BLOCK: usize = 1 << 21;
    let entries = BLOCK - 1000;
    let page_entries = rustix::param::page_size() / 4;
    let record = x_record_of::<BLOCK>(entries, 1, None);
    assert_eq!(record.blocks.len(), 1, "one block");
    let base = record.blocks[0].addr as *const u32;
    let resident = |from: usize, to: usize| {
        // SAFETY: inside the block's capacity (the pointer is only compared, not read).
        x_resident_pages(unsafe { base.add(from) }, (to - from) * 4)
    };
    assert!(resident(0, entries) >= entries / page_entries - 1);
    // The read from the back: after a read of `n` entries, the pages of the read ones are gone once
    // `X_MAPPED_FROM` bytes of them are, and every entry not read yet is as written.
    let mut reader = record.run_read::<false>(entries, x_read_page_bytes(), None);
    let mut read = Vec::new();
    let mut left = entries;
    while left > 0 {
        let n = 50_000.min(left);
        reader.pop(n, |entry| read.push(entry));
        left -= n;
        let granule = crate::utils::x_mapped::X_MAPPED_FROM / 4;
        // Every page that lies whole above the last release point plus a granule is returned.
        let kept = left + granule + 2 * page_entries;
        assert!(
            resident(kept.min(entries), entries) <= 1,
            "{left} entries left: pages of read entries still resident"
        );
        // SAFETY: entries `0..left` of the block, not read yet (their pages are resident).
        let unread = unsafe { std::slice::from_raw_parts(base, left) };
        assert!(unread.iter().copied().eq(0..left as u32));
    }
    assert_eq!(reader.finish(), 0);
    assert!(record.run_done());
    read.reverse();
    assert!(read.iter().copied().eq(0..entries as u32));
}

// No NCBI counterpart: RG-X 3a hs16 tests' record (line RG-X 85: read by run items). Entries `0..n`
// written to a new record of `BLOCK`-entry blocks, read back by the partition's run items of `chunk`
// entries each, from the top run to the bottom one (`XRunRead`) with a hits debt of `debt` bytes
// (`None`: no account, `XHitsDebt`); every entry read is checked against the one written. Returns
// the record's first block with its extent (`into_first`).
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn x_record_read_with_debt<const BLOCK: usize>(
    n: usize,
    chunk: usize,
    debt: Option<usize>,
) -> XFirst {
    let debt = debt.map(XHitsDebt::new);
    let runs: Vec<(usize, usize)> = (0..n.div_ceil(chunk))
        .rev()
        .map(|i| (i * chunk, ((i + 1) * chunk).min(n)))
        .collect();
    let record = x_record_of::<BLOCK>(n, runs.len(), debt.as_ref());
    let mut first = None;
    for &run in &runs {
        first = x_read_run(&record, run, 1 << 12, debt.as_ref());
    }
    first.expect("the record's end")
}

// No NCBI counterpart: RG-X 3a hs16 (T-e; line RG-X 85: run items). The partition reads every entry
// of a record as it was written whatever its hits debt (`XHitsDebt`): a page it returns never holds
// an entry it has not read yet (one block or several, no account, no debt, some debt, more debt
// than pages).
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn the_partition_reads_every_entry_as_written_whatever_its_debt() {
    const BLOCK: usize = 1 << 18;
    let page = rustix::param::page_size();
    for n in [200_000, 600_000] {
        for debt in [None, Some(0), Some(37 * page), Some(usize::MAX)] {
            let _ = x_record_read_with_debt::<BLOCK>(n, 50_000, debt);
        }
    }
}

// No NCBI counterpart: RG-X 3a hs16 (T-b; line RG-X 85: run items). The partition pays for the hits
// pages it must fault with read record pages, no more (`XHitsDebt`): with no debt every page it read
// stays resident (the next block's records write them, `into_first`), with a debt of `k` pages it
// returns `k` of them, from the top of those resident.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn the_partition_returns_as_many_read_record_pages_as_its_hits_debt() {
    const BLOCK: usize = 1 << 21;
    let page = rustix::param::page_size();
    let page_entries = page / 4;
    let n = 600 * page_entries + 100;
    let resident = |first: &XFirst, to: usize| x_resident_pages(first.0.as_ptr(), to * 4);
    let no_debt = x_record_read_with_debt::<BLOCK>(n, n / 2, Some(0));
    assert!(
        resident(&no_debt, n) >= 600,
        "no debt: the pages read stay resident ({} of 601)",
        resident(&no_debt, n)
    );
    let k = 200;
    let some_debt = x_record_read_with_debt::<BLOCK>(n, n / 2, Some(k * page));
    let left = resident(&some_debt, n);
    assert!(
        left.abs_diff(601 - k) <= 1,
        "a debt of {k} pages: {left} of 601 pages left"
    );
    assert!(
        resident(&some_debt, (600 - k) * page_entries) >= 600 - k,
        "the pages returned are the top ones"
    );
}

// No NCBI counterpart: RG-X 3a hs16 (T-d; line RG-X 85: run items). A record's first block keeps,
// as its extent (`into_first`), the entries from its start that its records wrote and whose pages
// the partition left resident: all it wrote with no debt, all but the top `k` pages with a debt of
// `k`.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn into_first_keeps_the_resident_prefix_the_partition_left() {
    const BLOCK: usize = 1 << 21;
    let page = rustix::param::page_size();
    let page_entries = page / 4;
    let n = 600 * page_entries + 100;
    let (_, extent) = x_record_read_with_debt::<BLOCK>(n, n / 2, Some(0));
    assert_eq!(extent, n, "no debt: the extent is every entry written");
    let k = 200;
    let (first, extent) = x_record_read_with_debt::<BLOCK>(n, n / 2, Some(k * page));
    assert!(
        extent.abs_diff(n - k * page_entries) <= page_entries,
        "a debt of {k} pages: extent {extent} of {n} entries"
    );
    assert!(
        x_resident_pages(first.as_ptr(), extent * 4) >= extent / page_entries,
        "the pages below the extent are resident"
    );
}

// No NCBI counterpart: line RG-X 85 (partition items = runs). The pages of a record that run items
// read in any order go back exactly once each (`x_release_raw`'s log on this thread), and only once
// every entry on them is read (a page that two runs share, as at every cut here, waits for the
// second): every page of a block after the first whatever the debt; of the first block, with no
// account every page, with a hits debt as many as it claims, from the top of each range read, the
// rest left resident, and its extent (`into_first`) at or below every page it returned, the pages
// below it resident. The debt pays for every page returned while it lasts and ends at 0, not below.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn run_items_return_each_record_page_once_after_its_last_entry_is_read() {
    // Three mapped blocks of 2^20 entries (4 MiB), the last in part.
    const BLOCK: usize = 1 << 20;
    let page = rustix::param::page_size();
    let pe = page / 4;
    let n = 2 * BLOCK + 300 * pe + 17;
    // Run cuts off the page grid, in each block and at a block's edge.
    let cuts = [
        0,
        200 * pe + 5,
        BLOCK - 3 * pe - 11,
        BLOCK + 101 * pe + 1,
        BLOCK + 700 * pe + 513,
        2 * BLOCK + 40 * pe + 3,
        n,
    ];
    let runs: Vec<(usize, usize)> = cuts.windows(2).map(|w| (w[0], w[1])).collect();
    for (what, order, debt_pages) in [
        ("top down, no account", [5, 4, 3, 2, 1, 0], None),
        ("shuffled, no account", [2, 5, 0, 3, 1, 4], None),
        ("shuffled, debt", [4, 1, 5, 0, 2, 3], Some(1500)),
        ("top down, debt", [5, 4, 3, 2, 1, 0], Some(1500)),
    ] {
        let debt = debt_pages.map(|pages| XHitsDebt::new(pages * page));
        X_PAGES_RETURNED.with(|log| log.borrow_mut().clear());
        let record = x_record_of::<BLOCK>(n, runs.len(), debt.as_ref());
        assert_eq!(record.blocks.len(), 3, "{what}: three blocks");
        let blocks: Vec<(usize, usize, usize, usize)> = record
            .blocks
            .iter()
            .map(|block| (block.addr, block.start, block.len, block.cap))
            .collect();
        // The block and its entries `lo..hi` (`hi` may pass its entries) of a returned range.
        let entries_of = |(from, to): (usize, usize)| {
            let b = blocks
                .iter()
                .position(|&(addr, _, _, cap)| addr <= from && to <= addr + cap * 4)
                .expect("a returned range lies in one block");
            let addr = blocks[b].0;
            (b, (from - addr) / 4, (to - addr) / 4)
        };
        let mut read: Vec<bool> = vec![false; runs.len()];
        let mut first = None;
        for &r in &order {
            first = x_read_run(&record, runs[r], 7919, debt.as_ref());
            read[r] = true;
            // Every returned range holds only entries of runs read (or none: past the entries).
            for range in X_PAGES_RETURNED.with(|log| log.borrow().clone()) {
                let (b, lo, hi) = entries_of(range);
                let (start, len) = (blocks[b].1, blocks[b].2);
                for (run, &(from, to)) in runs.iter().enumerate() {
                    let overlaps = start + lo < to && from < start + hi.min(len);
                    assert!(
                        !overlaps || read[run],
                        "{what}: block {b} entries {lo}..{hi} went back before run {run} was read"
                    );
                }
            }
        }
        let (kept, extent) = first.expect("the record's end");
        let log = X_PAGES_RETURNED.with(|log| log.borrow().clone());
        // No page twice: the ranges are disjoint.
        let mut sorted = log.clone();
        sorted.sort_unstable();
        assert!(
            sorted.windows(2).all(|w| w[0].1 <= w[1].0),
            "{what}: a page went back twice"
        );
        // Blocks 1 and 2: every page whole inside the block's room went back.
        let pages_back = |b: usize| -> usize {
            log.iter()
                .filter(|&&range| entries_of(range).0 == b)
                .map(|&(from, to)| (to - from) / page)
                .sum()
        };
        let whole = |b: usize| {
            let (addr, _, _, cap) = blocks[b];
            ((addr + cap * 4) / page * page - addr.next_multiple_of(page)) / page
        };
        for b in [1, 2] {
            assert_eq!(pages_back(b), whole(b), "{what}: block {b}'s pages");
        }
        let block0 = |range: &&(usize, usize)| entries_of(**range).0 == 0;
        match &debt {
            None => {
                assert_eq!(pages_back(0), whole(0), "{what}: block 0's pages");
                assert!(extent <= pe, "{what}: extent {extent}");
            }
            Some(debt) => {
                assert_eq!(debt.left(), 0, "{what}: the debt is spent");
                // Block 0 returns only the pages the debt claims for it (and some, as its runs
                // are read before or among the others').
                let back = pages_back(0);
                assert!(
                    back > 0 && back <= 1500.min(whole(0)),
                    "{what}: {back} pages of block 0 back"
                );
                assert!(
                    log.iter()
                        .filter(block0)
                        .all(|&range| entries_of(range).1 >= extent),
                    "{what}: a page went back below the extent {extent}"
                );
                assert!(
                    x_resident_pages(kept.as_ptr(), extent * 4) >= extent / pe,
                    "{what}: the pages below the extent {extent} are resident"
                );
            }
        }
    }
}

// No NCBI counterpart: RG-X 3a hs16 (T-a). A record that takes a kept first block back through the
// pool (`XSegmentPool::keep_records`, `take_all`, `XRecord::from_first`) writes the pages of its
// extent before it faults fresh ones and pays for none of them (`XDeadHits`): the same record
// written again pays nothing.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn a_kept_record_writes_its_extent_without_paying() {
    const BLOCK: usize = 1 << 21;
    let page_entries = rustix::param::page_size() / 4;
    let n = 300 * page_entries + 7;
    let pool = XSegmentPool::default();
    let first = x_record_read_with_debt::<BLOCK>(n, n / 2, Some(0));
    pool.keep_records(vec![first]);
    let first = pool.take_all().pop().expect("the kept first block");
    assert_eq!(first.1, n, "kept with its extent");
    let hits = vec![1i32; 1 << 20];
    pool.dead.lend(&hits);
    let lent = pool.dead.pages.load(Ordering::Relaxed);
    assert!(lent >= 1000, "{lent} pages lent");
    let mut again = XRecord::<BLOCK>::from_first(first);
    for index in 0..n as u32 {
        again.one(index);
        again.pay(Some(&pool.dead));
    }
    again.pay_rest(Some(&pool.dead));
    let left = pool.dead.pages.load(Ordering::Relaxed);
    let _ = pool.dead.close(hits.as_ptr() as usize);
    assert_eq!(left, lent, "the same record written again pays nothing");
}

// No NCBI counterpart: RG-X 3a hs16 (T-c). Pass 1 pays for each fresh page a record writes (past
// the extent its block kept) with one page of the lent hits (`XRecord::pay`, `XDeadHits::pay`),
// returned from the top of their resident pages.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn pass1_pays_one_lent_hits_page_per_fresh_record_page() {
    const BLOCK: usize = 1 << 21;
    let page_entries = rustix::param::page_size() / 4;
    let (kept, k) = (100 * page_entries, 300);
    let mut block = x_record_block(BLOCK).expect("room");
    block.extend(0..kept as u32);
    let hits = vec![1i32; 1 << 20];
    let hits_resident = || x_resident_pages(hits.as_ptr().cast(), hits.len() * 4);
    let dead = XDeadHits::default();
    dead.lend(&hits);
    let (lent, resident_before) = (dead.pages.load(Ordering::Relaxed), hits_resident());
    let mut record = XRecord::<BLOCK>::from_first((block, kept));
    for index in 0..(kept + k * page_entries) as u32 {
        record.one(index);
        record.pay(Some(&dead));
    }
    record.pay_rest(Some(&dead));
    let paid = lent - dead.pages.load(Ordering::Relaxed);
    let returned = resident_before - hits_resident();
    let _ = dead.close(hits.as_ptr() as usize);
    assert!(
        paid.abs_diff(k) <= 1,
        "{k} fresh pages written past the kept extent: {paid} lent pages paid"
    );
    assert_eq!(returned, paid, "each page paid is returned");
}

// No NCBI counterpart: memory only (line RG item X-bxmem-r). A record block that glibc maps is
// kept off transparent huge pages (`x_no_huge_pages`), where the kernel has them: its mapping
// carries the `nh` flag, so a block filled in part holds no page past the entries written.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn a_mapped_record_block_takes_no_huge_pages() {
    if !std::path::Path::new("/sys/kernel/mm/transparent_hugepage").exists() {
        return;
    }
    let mut record = XRecord::<X_RECORD_BLOCK>::new(x_mapped_record_entries());
    record.one(7);
    let first = record.last.as_ptr() as usize + (1 << 20);
    assert!(
        crate::utils::x_mapped::x_vm_flags_at(first)
            .iter()
            .any(|flag| flag == "nh"),
        "first block"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:759-768 (module header,
// "The bucket fill")
// Line RG item X-bxmem, review 1 point 4: the record fill in blocks of 1 and 64 entries (a query
// offset's appends over several blocks, a neighbour list longer than a block, the largest bucket
// past the first block, so that the fill's scratch is a vector of its appends) builds the
// count-and-fill builder's table, with and without the caller's count of the appends, on vectors
// lent by the pool too.
#[test]
fn the_record_fill_in_small_blocks_is_the_count_and_fill_build() {
    fn fill<const BLOCK: usize>(
        query: &[u8],
        locations: &[(i32, i32)],
        pooled: bool,
        appends: usize,
    ) -> XFlatCompressedLookup {
        match x_buckets_with::<_, BLOCK, X_COUNT_CHUNK>(
            Blosum62Compressed,
            5,
            1100,
            query,
            locations,
            XRecordFill {
                pooled,
                appends,
                ..XRecordFill::default()
            },
            None,
        ) {
            XBucketBuild::Built(Some(XFlatBuild::Table(table))) => table,
            _ => panic!("the record fill builds this table"),
        }
    }
    let mut rng = Random::xorshift(0x9b05_688c_2b3e_6c1f);
    for (length, letters) in [(300usize, &LETTERS[..]), (200, &FEW_LETTERS[..])] {
        let (query, locations, _) = queries(&mut rng, &[length], letters, 0);
        let want = flat_table(x_try_build_flat_in_chunks(
            5,
            1100,
            &query,
            &locations,
            X_COUNT_CHUNK,
            0,
        ));
        let cells = want.starts.len() - 1;
        let appends = want.starts[cells] as usize;
        let largest = (0..cells)
            .step_by(X_BUCKET_CELLS)
            .map(|cell| {
                let end = (cell + X_BUCKET_CELLS).min(cells);
                (want.starts[end] - want.starts[cell]) as usize
            })
            .max()
            .expect("a bucket");
        assert!(
            largest > 64,
            "{length} letters: {largest} appends in a bucket"
        );
        for (pooled, count) in [(false, 0), (false, appends), (true, 0)] {
            let what = format!("{length} letters, pooled {pooled}, count {count}");
            let freed_before = x_record_blocks_freed();
            let one = fill::<1>(&query, &locations, pooled, count);
            let freed_one = x_record_blocks_freed() - freed_before;
            let sixty_four = fill::<64>(&query, &locations, pooled, count);
            let freed_sixty_four = x_record_blocks_freed() - freed_before - freed_one;
            // The fill frees the record's blocks as it reads them (a forward read of the blocks
            // frees none): every block but the first, and no block holds more than BLOCK entries.
            assert!(freed_one > 0, "{what}: {freed_one} blocks freed (block 1)");
            assert!(
                freed_sixty_four + 1 >= appends.div_ceil(64),
                "{what}: {freed_sixty_four} blocks freed (block 64) of {appends} appends"
            );
            for mut got in [one, sixty_four] {
                x_assert_same_flat_tables_as(&what, &got, &want);
                if pooled {
                    x_give_back_wide_flat(&mut got);
                }
            }
        }
    }
}

// No NCBI counterpart: the bound on the appends past which the reference builder makes the table
// (`x_max_appends`, `TooLarge`; line RG item Q-BANK=B, review 1). The count pass (`x_flat_of`, its
// counts after chunks of 1, 4,096 and `X_COUNT_CHUNK` appends) and the record fill (`x_buckets_with`,
// blocks of 1, 64 and `X_RECORD_BLOCK` entries, on vectors lent by the pool too), with and without
// the caller's count of the appends, for BLOSUM62 and BLOSUM45: `TooLarge` exactly when the appends
// pass the bound (none, half of them, one below, at and one above them), else the unbounded table.
#[test]
fn the_serial_builders_stop_exactly_where_the_appends_pass_the_bound() {
    fn record<T: CompressedScores, const BLOCK: usize>(
        scores: T,
        query: &[u8],
        locations: &[(i32, i32)],
        pooled: bool,
        count: usize,
        bound: usize,
    ) -> Option<XFlatBuild> {
        match x_buckets_with::<_, BLOCK, X_COUNT_CHUNK>(
            scores,
            5,
            1100,
            query,
            locations,
            XRecordFill {
                pooled,
                appends: count,
                ..XRecordFill::default()
            },
            Some(bound),
        ) {
            XBucketBuild::Built(built) => built,
            XBucketBuild::Declined => panic!("the record fill declines this query"),
        }
    }
    fn check<S: CompressedScores>(scores: S, query: &[u8], locations: &[(i32, i32)], what: &str) {
        let want = flat_table(x_flat_of(
            scores,
            5,
            1100,
            query,
            locations,
            X_COUNT_CHUNK,
            0,
            None,
        ));
        let appends = want.hits.len();
        assert!(appends > 1, "{what}: {appends} appends");
        for bound in [0, appends / 2, appends - 1, appends, appends + 1] {
            for count in [0, appends] {
                let outcome = |how: &str, pooled: bool, built: Option<XFlatBuild>| {
                    let what =
                        format!("{what}: {how}, bound {bound}, count {count}, {appends} appends");
                    match built {
                        Some(XFlatBuild::TooLarge) => assert!(appends > bound, "{what}: TooLarge"),
                        Some(XFlatBuild::Table(mut got)) => {
                            assert!(appends <= bound, "{what}: a table");
                            x_assert_same_flat_tables_as(&what, &got, &want);
                            if pooled {
                                x_give_back_wide_flat(&mut got);
                            }
                        }
                        Some(XFlatBuild::OutOfMemory) => panic!("{what}: out of memory"),
                        None => panic!("{what}: no table"),
                    }
                };
                for chunk in [1, 4_096, X_COUNT_CHUNK] {
                    let built =
                        x_flat_of(scores, 5, 1100, query, locations, chunk, count, Some(bound));
                    outcome(&format!("count chunk {chunk}"), false, built);
                }
                for pooled in [false, true] {
                    let how = |block: usize| format!("record blocks of {block}, pooled {pooled}");
                    let built = record::<S, 1>(scores, query, locations, pooled, count, bound);
                    outcome(&how(1), pooled, built);
                    let built = record::<S, 64>(scores, query, locations, pooled, count, bound);
                    outcome(&how(64), pooled, built);
                    let built =
                        record::<S, X_RECORD_BLOCK>(scores, query, locations, pooled, count, bound);
                    outcome(&how(X_RECORD_BLOCK), pooled, built);
                }
            }
        }
    }
    let mut rng = Random::xorshift(0x1f83_d9ab_fb41_bd6b);
    let (query, locations, _) = queries(&mut rng, &[40, 25], &LETTERS, 1);
    check(Blosum62Compressed, &query, &locations, "BLOSUM62");
    let (query, locations, _) = queries(&mut rng, &[50], &FEW_LETTERS, 0);
    check(ScoringMatrix::Blosum45, &query, &locations, "BLOSUM45");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:340-404
// The scans: on random subjects (letters outside the alphabet none, rare, frequent; short
// subjects), the flat `scan_subject` gives the reference's hits and rounds for arrays from the
// longest cell up, and `for_each_cell` and the lean loop's list (`x_list_pairs_lean`) give the
// same hits.
#[test]
fn flat_scans_give_the_reference_scans_hits() {
    let mut rng = Random::xorshift(0x3c6e_f372_fe94_f82b);
    for (threshold, letters) in [
        (1100, &FEW_LETTERS[..]),
        (900, &[1u8, 11, 17][..]),
        (1300, &LETTERS[..]),
    ] {
        let lengths = [120usize, 75, 200, 33];
        let (query, locations, _) = queries(&mut rng, &lengths, letters, 1);
        let reference = try_build_blosum62_compressed_lookup(5, threshold, &query, &locations)
            .map(Result::unwrap)
            .expect("word size 5");
        let flat = flat_table(x_try_build_flat_compressed_lookup(
            5, threshold, &query, &locations,
        ));
        assert!(reference.longest_chain > 5, "cells with overflow lists");
        let used = flat.starts.windows(2).filter(|w| w[1] > w[0]).count();
        assert!(used > 0, "cells with hits");
        let longest = reference.longest_chain as usize;
        let mut subjects = Vec::new();
        for outside_one_in in [0usize, 50, 6, 2] {
            for _ in 0..5 {
                let length = 1 + rng.below(300);
                let mut subject = random_subject(&mut rng, length, outside_one_in);
                if length > 60 && rng.below(2) == 0 {
                    let from = rng.below(query.len() - 60);
                    let to = rng.below(length - 50);
                    subject[to..to + 50].copy_from_slice(&query[from..from + 50]);
                }
                subjects.push(subject);
            }
        }
        for length in 1..=6 {
            subjects.push(random_subject(&mut rng, length, 0));
        }
        let mut cells = Vec::new();
        for (n, subject) in subjects.iter().enumerate() {
            let length = subject.len() - 1;
            let mut expected = None;
            for array_size in [longest, longest + 1, 2 * longest + 3, 4096 + longest] {
                let (want, want_rounds) =
                    rounds(5, length, array_size, |ranges, pairs, size, range| {
                        reference.scan_subject(subject, ranges, pairs, size, range)
                    });
                let (got, got_rounds) =
                    rounds(5, length, array_size, |ranges, pairs, size, range| {
                        flat.scan_subject::<X_BLASTP>(subject, ranges, pairs, size, range)
                    });
                assert_eq!(got, want, "subject {n}, array {array_size}");
                assert_eq!(got_rounds, want_rounds, "subject {n}, array {array_size}");
                expected.get_or_insert(want);
            }
            // On the scratch of the subject before and on a new one.
            for mut scratch in [std::mem::take(&mut cells), Vec::new()] {
                let mut fused = Vec::new();
                flat.for_each_cell(subject, length, &mut scratch, |s, hits| {
                    fused.extend(hits.iter().map(|&q| (s as u32, q as u32)));
                });
                assert_eq!(Some(fused), expected, "subject {n}: for_each_cell");
                cells = scratch;
            }
            // The lean loop's list (`x_list_pairs_lean`, two offsets per step) on a subject of
            // a word or more with its sentinel; a shorter one, or one without the sentinel, is
            // declined.
            assert_eq!(
                flat.x_pairs_fit(subject, length),
                length >= 5,
                "subject {n}: fits"
            );
            assert!(
                !flat.x_pairs_fit(&subject[..length], length),
                "subject {n}: no sentinel"
            );
            if length < 5 {
                continue;
            }
            let want_list = cells.clone();
            let mut lean = Vec::new();
            // SAFETY: x_pairs_fit holds (asserted above).
            unsafe { flat.x_list_pairs_lean::<X_BLASTP>(subject, length, &mut lean) };
            assert_eq!(lean, want_list, "subject {n}: x_list_pairs_lean's list");
            assert!(
                lean.capacity() >= lean.len() + X_STARTS_AHEAD,
                "subject {n}: lean reserve"
            );
            let listed: Vec<(u32, u32)> = lean
                .iter()
                .flat_map(|&(s, index)| {
                    flat.cell(index as usize)
                        .iter()
                        .map(move |&q| (s as u32, q as u32))
                })
                .collect();
            assert_eq!(Some(listed), expected, "subject {n}: x_list_pairs_lean");
        }
    }
}

// The lean loop (`x_list_pairs_lean`): `x * 19,088,744 >> 32` is `x / 225` below 15^6, NCBI's
// reciprocal multiply is `x / 15` there (the indices of word lengths up to 6), and the multiply
// by the inverse of 15 is `x / 15` on its multiples. NCBI's reciprocal multiply of word length 7
// (10 letters, `compressed_lookup_parameters`) is `x / 10` below 10^7, the indices of that word
// length (the block lister of LOSAT_X_CLUTBLOCK, `x_clut_scan.rs`, reads them as sums of digits).
#[test]
fn the_scan_divisions_are_exact_below_the_indexes_of_each_word_length() {
    assert_eq!(compressed_lookup_parameters(7), Some((10, 429_496_730)));
    assert_eq!(compressed_lookup_parameters(6), Some((15, 286_331_154)));
    for x in 0..10i32.pow(7) {
        assert_eq!(
            compressed_reciprocal_divide(x, 429_496_730),
            x / 10,
            "x {x}"
        );
    }
    for x in 0..15i64.pow(6) {
        assert_eq!((x * 19_088_744) >> 32, x / 225, "x {x}");
        assert_eq!(
            i64::from(compressed_reciprocal_divide(x as i32, 286_331_154)),
            x / 15,
            "x {x}"
        );
        if x % 15 == 0 {
            assert_eq!(
                i64::from((x as u32).wrapping_mul(0xEEEE_EEEF)),
                x / 15,
                "x {x}"
            );
        }
    }
}

// The lean loop (`x_list_pairs_lean`): the list two offsets per step on word length 6 too, and
// the tables and subjects it declines.
#[test]
fn the_pairs_scan_lists_word_length_six_and_declines_outside_its_range() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c909);
    let (query, locations, _) = queries(&mut rng, &[200usize, 150], &LETTERS[..], 1);
    let mut flat6 = flat_table(x_try_build_flat_compressed_lookup(
        6, 1100, &query, &locations,
    ));
    // A table with under 1 % of its cells used takes a coarser shift of its bits (NCBI's
    // `pv_array_bts`), which the scan declines; this one has one bit per cell.
    let probe = random_subject(&mut rng, 60, 0);
    assert_eq!(
        flat6.pv_array_bts, PV_ARRAY_BTS as i32,
        "a denser word-6 table"
    );
    assert!(flat6.x_pairs_fit(&probe, 60));
    flat6.pv_array_bts += 2;
    assert!(!flat6.x_pairs_fit(&probe, 60), "coarse bits");
    flat6.pv_array_bts -= 2;
    let mut cells = Vec::new();
    let mut found = 0;
    for outside_one_in in [0usize, 6, 2] {
        for length in [1usize, 5, 6, 7, 8, 60, 301] {
            let subject = random_subject(&mut rng, length, outside_one_in);
            assert_eq!(flat6.x_pairs_fit(&subject, length), length >= 6);
            if length < 6 {
                continue;
            }
            let mut want = Vec::new();
            flat6.for_each_cell(&subject, length, &mut cells, |s, hits| {
                want.extend(hits.iter().map(|&q| (s, q)));
            });
            let want_list = cells.clone();
            let mut lean = Vec::new();
            // SAFETY: x_pairs_fit holds (asserted above).
            unsafe { flat6.x_list_pairs_lean::<X_BLASTP>(&subject, length, &mut lean) };
            assert_eq!(lean, want_list, "length {length}: list");
            found += want.len();
            let got: Vec<(i32, i32)> = lean
                .iter()
                .flat_map(|&(s, index)| flat6.cell(index as usize).iter().map(move |&q| (s, q)))
                .collect();
            assert_eq!(got, want, "length {length}");
        }
    }
    assert!(found > 0, "word length 6 finds hits");
    let subject = random_subject(&mut rng, 50, 0);
    assert!(
        !flat6.x_pairs_fit(&subject, 51),
        "no byte past the last word"
    );
    assert!(!flat6.x_pairs_fit(&subject, 52), "length past the buffer");
    flat6.reciprocal_alphabet_size += 1;
    assert!(!flat6.x_pairs_fit(&subject, 50), "another reciprocal");
    flat6.reciprocal_alphabet_size -= 1;
    flat6.pv.pop();
    assert!(!flat6.x_pairs_fit(&subject, 50), "bits short of 15^6");
}

/// `x_bx_buckets_on`'s build on vectors of its own, as the other matrices' builds are.
fn x_bx_buckets_unpooled<const WORD: usize>(
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    parts: usize,
) -> XBucketBuild<u16> {
    x_bx_buckets_with::<_, u16, [u8; WORD], X_COUNT_CHUNK>(
        Blosum62Compressed,
        WORD,
        scaled_threshold,
        query,
        locations,
        false,
        parts,
        None,
        |word| word.try_into().expect("a word of the word length"),
    )
}

// BLASTX's bucket fill (`u16` offsets, on kept vectors or not) makes
// `x_buckets_on`'s table with its offsets narrowed: queries of one segment and of several,
// low-complexity ones whose cells pass 32 offsets (the scan order), and one of `X_U16_LETTERS`
// letters.
#[test]
#[cfg_attr(
    target_pointer_width = "32",
    ignore = "builds a table of over 268 million appends (threshold 1100), the most a 32-bit target takes (`x_max_appends`: the record's doubling stays below isize::MAX bytes); there the product takes the TooLarge fallback, so this table is not built"
)]
fn pooled_flat_tables_equal_the_unpooled_ones_on_kept_vectors() {
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let segments = |length: usize, pieces: usize| -> Vec<(i32, i32)> {
        let step = length / pieces;
        (0..pieces)
            .map(|p| {
                let from = p * step;
                let to = if p + 1 == pieces {
                    length
                } else {
                    from + step - 3
                };
                (from as i32, to as i32 - 1)
            })
            .collect()
    };
    let wide = |query: &[u8], locations: &[(i32, i32)]| match x_buckets_on(
        5,
        1100,
        query,
        locations,
        XRecordFill::default(),
    ) {
        XBucketBuild::Built(Some(XFlatBuild::Table(table))) => x_narrow_flat(table),
        _ => panic!("the bucket fill builds this table"),
    };
    let table = |built: XBucketBuild<u16>| match built {
        XBucketBuild::Built(Some(XFlatBuild::Table(table))) => table,
        _ => panic!("BLASTX's bucket fill builds this table"),
    };
    let same = |got: &XFlatCompressedLookup<u16>, want: &XFlatCompressedLookup<u16>, what: &str| {
        assert_eq!(got.hits, want.hits, "{what}");
        assert_eq!(got.starts, want.starts, "{what}");
        assert_eq!(got.pv, want.pv, "{what}");
        assert_eq!(got.longest_chain, want.longest_chain, "{what}");
        assert_eq!(got.pv_array_bts, want.pv_array_bts, "{what}");
        assert_eq!(got.word_length, want.word_length, "{what}");
    };
    let mut alive = None;
    let mut longest = 0;
    for (round, (length, pieces, repeat)) in [
        (3_000, 1, 0),
        (40, 1, 0),
        (9_000, 3, 0),
        (200, 1, 0),
        (20_000, 6, 0),
        (7, 1, 0),
        (1_500, 2, 40),
        (20_000, 1, 0),
        (6_000, 4, 200),
        // `random_subject` adds a letter.
        (X_U16_LETTERS - 1, 6, 0),
    ]
    .into_iter()
    .enumerate()
    {
        let mut query = random_subject(&mut rng, length, 0);
        // Low complexity: the first `repeat` letters repeat one word.
        for (i, letter) in query.iter_mut().take(repeat).enumerate() {
            *letter = [1, 5, 9, 1, 5][i % 5];
        }
        let locations = segments(length, pieces);
        let want = wide(&query, &locations);
        longest = longest.max(want.longest_chain);
        let unpooled = table(x_bx_buckets_unpooled::<5>(1100, &query, &locations, 1));
        same(&unpooled, &want, &format!("round {round} unpooled"));
        let got = table(x_bx_buckets_on::<5>(1100, &query, &locations, 1));
        same(&got, &want, &format!("round {round} pooled"));
        match round % 3 {
            0 => {
                if let Some(mut kept) = alive.replace(got) {
                    x_give_back_flat(&mut kept);
                }
            }
            // Values no table holds: the build must write every entry it keeps (starts, hits)
            // and clear the PV array.
            _ => {
                let mut poisoned = got;
                poisoned.starts.fill(u32::MAX);
                poisoned.hits.fill(u16::MAX);
                poisoned.pv.fill(u32::MAX);
                x_give_back_flat(&mut poisoned);
            }
        }
    }
    if let Some(mut kept) = alive {
        x_give_back_flat(&mut kept);
    }
    assert!(longest > 32, "a cell passes 32 offsets ({longest})");
}

// BLASTX's table: `u16` offsets up to `X_U16_LETTERS` letters, `i32` ones past them;
// the count-and-fill builder's table (where the bucket fill declines) narrowed is the bucket
// fill's, here on locations out of query order.
#[test]
#[cfg_attr(
    target_pointer_width = "32",
    ignore = "builds a table of over 268 million appends (threshold 1100), the most a 32-bit target takes (`x_max_appends`: the record's doubling stays below isize::MAX bytes); there the product takes the TooLarge fallback, so this table is not built"
)]
fn blastx_tables_take_u16_offsets_up_to_their_letters() {
    let mut rng = Random::xorshift(0x2545_F491_4F6C_DD1D);
    let query = random_subject(&mut rng, X_U16_LETTERS + 1, 0);
    let all = [(0, query.len() as i32 - 1)];
    assert!(matches!(
        x_bx_build_compressed_lookup::<5>(1100, &query, &all, 1),
        Some(Ok(XBxCompressedLookup::Wide(_)))
    ));
    let query = &query[..X_U16_LETTERS];
    assert!(matches!(
        x_bx_build_compressed_lookup::<5>(1100, query, &[(0, query.len() as i32 - 1)], 1),
        Some(Ok(XBxCompressedLookup::Flat(_)))
    ));
    let swapped = [(5_000, 9_999), (0, 4_999)];
    let XBucketBuild::Built(Some(XFlatBuild::Table(got))) =
        x_bx_buckets_unpooled::<5>(1100, query, &swapped, 1)
    else {
        panic!("BLASTX's bucket fill builds this table");
    };
    let Some(XFlatBuild::Table(want)) =
        x_try_build_flat_in_chunks(5, 1100, query, &swapped, X_COUNT_CHUNK, 0)
    else {
        panic!("the count-and-fill builder builds this table");
    };
    let want = x_narrow_flat(want);
    assert_eq!(got.starts, want.starts);
    assert_eq!(got.hits, want.hits);
    assert_eq!(got.pv, want.pv);
    assert_eq!(got.longest_chain, want.longest_chain);
}

// Line NP, SC9e: BLASTX's bucket fill in parts (`x_bx_buckets_with`) makes the one-part fill's
// table, slot for slot, on a pool of 4 threads: BLOSUM62's (`u16`) and BLOSUM45's (`i32`, which
// is also the record fill's, `x_buckets_of`), on segments with gaps, low-complexity ones whose
// cells pass 32 offsets (the scan order), runs cut inside segments, more parts than offsets, and
// an empty query. The runs (`x_offset_parts`) hold every offset once, in order.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn blastx_bucket_fill_in_parts_is_the_one_part_fill() {
    fn offsets(word: usize, runs: &[Vec<(i32, i32)>]) -> Vec<i32> {
        let mut all = Vec::new();
        for run in runs {
            for &(left, right) in run {
                all.extend(left..=right - word as i32 + 1);
            }
        }
        all
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x2545_F491_4F6C_DD1D);
    let mut longest = 0;
    for (round, (length, segments, repeat)) in [
        (4_400, vec![(3, 1_499), (1_501, 2_998), (3_001, 4_399)], 0),
        (9_000, vec![(0, 2_999), (3_002, 5_999), (6_004, 8_999)], 0),
        (1_500, vec![(0, 1_499)], 300),
        (12, vec![(0, 11)], 0),
        (0, vec![], 0),
    ]
    .into_iter()
    .enumerate()
    {
        let mut query = random_subject(&mut rng, length, 0);
        for (i, letter) in query.iter_mut().take(repeat).enumerate() {
            *letter = [1, 5, 9, 1, 5][i % 5];
        }
        let serial = offsets(5, &x_offset_parts(5, &segments, 1).expect("the runs' room"));
        let every: Vec<i32> = segments
            .iter()
            .flat_map(|&(left, right)| left..=right - 4)
            .collect();
        assert_eq!(serial, every, "round {round}: one run");
        for parts in [2, 3, 7, 64] {
            let runs = x_offset_parts(5, &segments, parts).expect("the runs' room");
            assert!(runs.len() <= parts, "round {round}: at most {parts} runs");
            assert_eq!(offsets(5, &runs), serial, "round {round}: {parts} runs");
        }
        let narrow = |parts: usize| x_bx_buckets_unpooled::<5>(1100, &query, &segments, parts);
        let wide = |parts: usize| {
            x_bx_buckets_with::<_, i32, [u8], X_COUNT_CHUNK>(
                ScoringMatrix::Blosum45,
                5,
                1100,
                &query,
                &segments,
                false,
                parts,
                None,
                |word| word,
            )
        };
        let XBucketBuild::Built(Some(XFlatBuild::Table(want))) = narrow(1) else {
            panic!("round {round}: BLASTX's bucket fill builds this table");
        };
        let XBucketBuild::Built(Some(XFlatBuild::Table(want_wide))) = wide(1) else {
            panic!("round {round}: BLASTX's bucket fill builds BLOSUM45's table");
        };
        let record_fill = |parts: usize| {
            x_buckets_of(
                ScoringMatrix::Blosum45,
                5,
                1100,
                &query,
                &segments,
                XRecordFill {
                    parts,
                    ..XRecordFill::default()
                },
            )
        };
        let XBucketBuild::Built(Some(XFlatBuild::Table(record))) = record_fill(1) else {
            panic!("round {round}: the record fill builds BLOSUM45's table");
        };
        assert_eq!(want_wide.starts, record.starts, "round {round}: B45 starts");
        assert_eq!(want_wide.hits, record.hits, "round {round}: B45 hits");
        assert_eq!(want_wide.pv, record.pv, "round {round}: B45 pv");
        assert_eq!(
            want_wide.longest_chain, record.longest_chain,
            "round {round}"
        );
        assert_eq!(want_wide.pv_array_bts, record.pv_array_bts, "round {round}");
        longest = longest.max(want.longest_chain);
        for parts in [2, 3, 5, 64] {
            let what = format!("round {round} in {parts} parts");
            let XBucketBuild::Built(Some(XFlatBuild::Table(got))) = pool.install(|| narrow(parts))
            else {
                panic!("{what}: no table");
            };
            assert_eq!(got.starts, want.starts, "{what}: starts");
            assert_eq!(got.hits, want.hits, "{what}: hits");
            assert_eq!(got.pv, want.pv, "{what}: pv");
            assert_eq!(got.longest_chain, want.longest_chain, "{what}");
            assert_eq!(got.pv_array_bts, want.pv_array_bts, "{what}");
            let XBucketBuild::Built(Some(XFlatBuild::Table(got))) = pool.install(|| wide(parts))
            else {
                panic!("{what}: no BLOSUM45 table");
            };
            assert_eq!(got.starts, want_wide.starts, "{what}: B45 starts");
            assert_eq!(got.hits, want_wide.hits, "{what}: B45 hits");
            assert_eq!(got.pv, want_wide.pv, "{what}: B45 pv");
            assert_eq!(got.longest_chain, want_wide.longest_chain, "{what}");
            // The record fill in parts (line RG item X-bxmem-r).
            let XBucketBuild::Built(Some(XFlatBuild::Table(got))) =
                pool.install(|| record_fill(parts))
            else {
                panic!("{what}: no BLOSUM45 record table");
            };
            x_assert_same_flat_tables_as(&what, &got, &record);
        }
    }
    assert!(longest > 32, "a cell passes 32 offsets ({longest})");
}

// No NCBI counterpart: the bucket fills' PV (line RG item X-bxmem-r). The bits of a backbone of
// word size 6 or 7 set at `PV_ARRAY_BTS` (as the fills set them) and folded to a larger shift
// (`x_pv_at_shift`) are the bits set at that shift (`compressed_pv_set`, as the count-and-fill
// builder sets them) in an array of its length, at the shift `finalize` chooses for few non-empty
// cells and at others; at `PV_ARRAY_BTS` the array is unchanged.
#[test]
fn the_pv_folded_to_a_larger_shift_is_the_pv_set_at_that_shift() {
    let mut rng = Random::xorshift(0xa54f_f53a_5f1d_36f1);
    for word in [6, 7] {
        let backbone_size = XHeader::new(word).expect("word size 6 or 7").backbone_size;
        let mut cells = vec![
            0,
            1,
            31,
            32,
            33,
            1_023,
            1_024,
            4_095,
            4_096,
            backbone_size / 2,
            backbone_size - 2,
            backbone_size - 1,
        ];
        cells.extend((0..40).map(|_| rng.below(backbone_size)));
        let chosen = PV_ARRAY_BTS + ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
        assert!(chosen > PV_ARRAY_BTS, "word {word}: shift {chosen}");
        for shift in (PV_ARRAY_BTS..=PV_ARRAY_BTS + 4).chain([chosen]) {
            let mut folded = vec![0u32; (backbone_size >> PV_ARRAY_BTS) + 1];
            let mut want = vec![0u32; (backbone_size >> shift) + 1];
            for &cell in &cells {
                compressed_pv_set(&mut folded, cell, PV_ARRAY_BTS);
                compressed_pv_set(&mut want, cell, shift);
            }
            let unfolded = folded.clone();
            x_pv_at_shift(&mut folded, backbone_size, shift);
            assert!(
                folded == want,
                "word {word} shift {shift}: not the PV set at it"
            );
            if shift == PV_ARRAY_BTS {
                assert!(folded == unfolded, "word {word}: changed at PV_ARRAY_BTS");
            }
            for &cell in &cells {
                assert!(
                    compressed_pv_test(&folded, cell, shift),
                    "word {word} shift {shift}"
                );
            }
        }
        let mut empty = vec![0u32; (backbone_size >> PV_ARRAY_BTS) + 1];
        x_pv_at_shift(&mut empty, backbone_size, chosen);
        assert!(empty.len() == (backbone_size >> chosen) + 1 && empty.iter().all(|&w| w == 0));
    }
}

// No NCBI counterpart: a test input (line RG item X-bxmem-r). The first threshold from `base` up,
// in steps of 300, at which `pv_array_bts` (the PV shift of a table of a test's query at that
// threshold) is above `PV_ARRAY_BTS`: non-empty cells no more than 1 % of the backbone
// (`finalize`). A query long enough to cut into many runs has more at the word sizes' thresholds.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_first_larger_pv_shift(base: i32, pv_array_bts: impl Fn(i32) -> i32) -> i32 {
    (0..40)
        .map(|step| base + 300 * step)
        .find(|&threshold| pv_array_bts(threshold) > PV_ARRAY_BTS as i32)
        .expect("a threshold with a PV shift above PV_ARRAY_BTS")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (see
// `x_try_build_flat_by_buckets`)
// Line RG item X-bxmem-r: at word sizes 6 and 7, at the word size's threshold and at the first one
// with a PV shift above `PV_ARRAY_BTS` (`x_first_larger_pv_shift`), the record fill
// (`i32` offsets) in 2, 3, 7 and 64 parts on a pool of 4 threads (each cut into more than one run)
// builds its one-part table slot for slot, BLOSUM62's (`x_buckets_on`) and BLOSUM45's
// (`x_buckets_of`), in record blocks of 64 entries too (a run's appends over many blocks) and on
// vectors lent by the pool; the one-part table is the count-and-fill builder's.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_record_fill_in_parts_at_word_sizes_six_and_seven_is_the_one_part_fill() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x1f83_d9ab_fb41_bd6b);
    let query = random_subject(&mut rng, 1_600, 0);
    let segments = [(2, 699), (702, 1_299), (1_303, 1_599)];
    for (matrix, word, base) in [
        (ScoringMatrix::Blosum62, 6, 2100),
        (ScoringMatrix::Blosum62, 7, 2025),
        (ScoringMatrix::Blosum45, 6, 2100),
        (ScoringMatrix::Blosum45, 7, 2025),
    ] {
        let reference = |threshold: i32| {
            flat_table(match matrix {
                ScoringMatrix::Blosum62 => {
                    x_try_build_flat_in_chunks(word, threshold, &query, &segments, X_COUNT_CHUNK, 0)
                }
                _ => x_try_build_flat_of(matrix, word, threshold, &query, &segments, X_COUNT_CHUNK),
            })
        };
        let larger = x_first_larger_pv_shift(base, |threshold| reference(threshold).pv_array_bts);
        for threshold in [base, larger] {
            let build = |parts: usize, small: bool, pooled: bool| {
                let fill = XRecordFill {
                    pooled,
                    parts,
                    ..XRecordFill::default()
                };
                let built = match (matrix, small) {
                    (ScoringMatrix::Blosum62, false) => {
                        x_buckets_on(word, threshold, &query, &segments, fill)
                    }
                    (ScoringMatrix::Blosum62, true) => x_buckets_with::<_, 64, X_COUNT_CHUNK>(
                        Blosum62Compressed,
                        word,
                        threshold,
                        &query,
                        &segments,
                        fill,
                        None,
                    ),
                    (_, false) => x_buckets_of(matrix, word, threshold, &query, &segments, fill),
                    (_, true) => x_buckets_with::<_, 64, X_COUNT_CHUNK>(
                        matrix, word, threshold, &query, &segments, fill, None,
                    ),
                };
                match built {
                    XBucketBuild::Built(Some(XFlatBuild::Table(table))) => table,
                    _ => panic!("{matrix:?} word {word} in {parts} parts: no record table"),
                }
            };
            let reference = reference(threshold);
            let what = format!("{matrix:?} word {word} threshold {threshold}");
            let appends = *reference.starts.last().expect("the number of hits") as usize;
            assert!(appends > 8 * 64, "{what}: {appends} appends");
            let want = build(1, false, false);
            x_assert_same_flat_tables_as(&what, &want, &reference);
            x_assert_same_flat_tables_as(
                &format!("{what}, blocks of 64"),
                &build(1, true, false),
                &want,
            );
            for parts in [2, 3, 7, 64] {
                assert!(
                    x_offset_parts(word, &segments, parts)
                        .expect("the runs' room")
                        .len()
                        > 1,
                    "{what}: {parts} parts in one run"
                );
                let what = format!("{what} in {parts} parts");
                for small in [false, true] {
                    let got = pool.install(|| build(parts, small, false));
                    x_assert_same_flat_tables_as(&format!("{what}, small {small}"), &got, &want);
                }
            }
            let mut got = pool.install(|| build(3, false, true));
            x_assert_same_flat_tables_as(&format!("{what} in 3 parts, pooled"), &got, &want);
            x_give_back_wide_flat(&mut got);
        }
    }
}

// No NCBI counterpart: the query offsets of each of `parts` runs of a bucket fill in parts
// (`x_offset_parts`), in order.
fn x_run_offsets(word: usize, segments: &[(i32, i32)], parts: usize) -> Vec<Vec<usize>> {
    x_offset_parts(word, segments, parts)
        .expect("the runs' room")
        .iter()
        .map(|cuts| {
            cuts.iter()
                .flat_map(|&(left, right)| left as usize..=(right + 1) as usize - word)
                .collect()
        })
        .collect()
}

// No NCBI counterpart: the appends of `run`'s first query offset with any (0: none), `at` each query
// offset's appends: where the run stops at bound 0 (its own appends pass it).
fn x_first_appends(at: &[usize], run: &[usize]) -> usize {
    run.iter()
        .map(|&offset| at[offset])
        .find(|&made| made > 0)
        .unwrap_or(0)
}

// No NCBI counterpart: the appends that the runs of the record fill in parts (`x_buckets_with`) have
// made where it stops at `bound`, the runs taken one after another (`x_in_order`) and each reporting
// to `appended` after each query offset with appends (`CHUNK` 1): the appends of the query offsets
// in order up to the first at which they pass `bound` (its run stops there: its own appends or
// `appended` pass the bound), then each later run's first appends (its first report passes the
// bound, or finds a run's stop). `None`: the appends do not pass it. `at`: each query offset's
// appends; `runs`: each run's query offsets (`x_run_offsets`). Of one run: the serial fill's appends
// at its stop, also those of BLASTX's fill in parts taken in order (`x_bx_buckets_with`: a part
// whose chunks passed the bound makes no more appends).
fn x_appends_made_in_order(at: &[usize], runs: &[Vec<usize>], bound: usize) -> Option<usize> {
    let mut made = 0;
    for (index, run) in runs.iter().enumerate() {
        for &offset in run {
            made += at[offset];
            if made > bound {
                let later: usize = runs[index + 1..]
                    .iter()
                    .map(|run| x_first_appends(at, run))
                    .sum();
                return Some(made + later);
            }
        }
    }
    None
}

// No NCBI counterpart: a bound at which, in `x_appends_made_in_order`'s order, the second run stops
// on the first run's stop alone (`stopped`): the first run stops on its own appends at a query
// offset whose appends exceed the second run's first (the bound: the appends before that offset and
// the second run's first), which `appended` leaves at the bound, so that the second run stops
// before its second query offset with appends (`None` where either run has no such offset).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_bound_stopped_by_another_run(at: &[usize], runs: &[Vec<usize>]) -> Option<usize> {
    let [first_run, second_run, ..] = runs else {
        return None;
    };
    let mut second = second_run
        .iter()
        .map(|&offset| at[offset])
        .filter(|&made| made > 0);
    let first = second.next()?;
    second.next()?;
    let mut before = 0;
    for &offset in first_run {
        if at[offset] > first {
            return Some(before + first);
        }
        before += at[offset];
    }
    None
}

// No NCBI counterpart: `build`'s result, and the appends its bucket fill had made where it returned
// `TooLarge` on this thread (`X_APPENDS_AT_TOO_LARGE`; 0: none).
fn x_and_appends_at_too_large<R>(build: impl FnOnce() -> R) -> (R, usize) {
    X_APPENDS_AT_TOO_LARGE.with(|made| made.set(0));
    let built = build();
    (built, X_APPENDS_AT_TOO_LARGE.with(|made| made.replace(0)))
}

// No NCBI counterpart: `x_and_appends_at_too_large` with the runs of a bucket fill in parts taken one
// after another, in order: on a pool of one thread, whose thread takes the items in order before
// the tasks it spawns start (`x_one_latch_pass`), or in a build without threads on this thread
// (`x_bucket_items`).
fn x_in_order<R: Send>(build: impl FnOnce() -> R + Send) -> (R, usize) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .expect("test pool")
            .install(|| x_and_appends_at_too_large(build))
    }
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    {
        x_and_appends_at_too_large(build)
    }
}

// No NCBI counterpart: the bound on the appends of the record fill in parts (`x_buckets_with`,
// `x_max_bucket_appends`; line RG item X-bxmem-r, reviews 1 and 2): `TooLarge` exactly when the
// appends pass the bound, else the one-part table slot for slot and where runs stop. BLOSUM62's and
// BLOSUM45's tables at word size 6, in 2, 3 and 64 parts (`x_bucket_pieces` runs) on a pool of 4
// threads, in record blocks of `X_RECORD_BLOCK` entries with a report to `appended` every
// `X_COUNT_CHUNK` appends (`Pool`) and of 64 entries with a report after each query offset with
// appends (`PoolSmall`), at the bounds: none; 0; one below a run's most appends (that run stops); a
// run's most, which no run passes alone; one below, at and one above the appends. At bound 0 each
// run stops at its first query offset with appends (its own appends pass the bound, as at one
// part), whatever the order of the runs; with a report after each query offset with appends the
// runs make at most the bound and one query offset's appends each. Then, in the same parts, the runs
// one after another (`x_in_order`) with a report after each query offset with appends: exactly
// `x_appends_made_in_order`'s appends at 0, one below a run's most, a run's most (where `appended`
// alone stops the runs, before the build has made its appends) and the bound at which a run stops
// on another's stop alone (`x_bound_stopped_by_another_run`). Then a table whose runs pass
// `X_COUNT_CHUNK` appends, in 2 parts (`Pool`; the same bounds, and in order): every compressed word
// a neighbor (15^5 appends) of each of 18 query offsets, 16 runs, the first and the ninth of 2
// offsets.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn the_record_fill_in_parts_stops_exactly_where_the_appends_pass_the_bound() {
    // How a build runs (above).
    #[derive(Clone, Copy, Debug)]
    enum How {
        Pool,
        PoolSmall,
        InOrder,
    }
    fn record<S: CompressedScores + Send + Sync>(
        pool: &rayon::ThreadPool,
        scores: S,
        word: usize,
        threshold: i32,
        query: &[u8],
        segments: &[(i32, i32)],
        parts: usize,
        how: How,
        bound: Option<usize>,
    ) -> (XBucketBuild, usize) {
        let fill = || XRecordFill {
            parts,
            ..XRecordFill::default()
        };
        match how {
            How::Pool => pool.install(|| {
                x_and_appends_at_too_large(|| {
                    x_buckets_with::<_, X_RECORD_BLOCK, X_COUNT_CHUNK>(
                        scores,
                        word,
                        threshold,
                        query,
                        segments,
                        fill(),
                        bound,
                    )
                })
            }),
            How::PoolSmall => pool.install(|| {
                x_and_appends_at_too_large(|| {
                    x_buckets_with::<_, 64, 1>(
                        scores,
                        word,
                        threshold,
                        query,
                        segments,
                        fill(),
                        bound,
                    )
                })
            }),
            How::InOrder => x_in_order(|| {
                x_buckets_with::<_, X_RECORD_BLOCK, 1>(
                    scores,
                    word,
                    threshold,
                    query,
                    segments,
                    fill(),
                    bound,
                )
            }),
        }
    }
    // The number of `parts` with a bound at which a run stops on another's stop alone
    // (`x_bound_stopped_by_another_run`). The one-part table is `reference` where given.
    fn check(
        build: impl Fn(usize, How, Option<usize>) -> (XBucketBuild, usize),
        reference: Option<XFlatCompressedLookup>,
        word: usize,
        letters: usize,
        segments: &[(i32, i32)],
        parts: &[usize],
        hows: &[How],
        what: &str,
    ) -> usize {
        let (XBucketBuild::Built(Some(XFlatBuild::Table(want))), _) = build(1, How::Pool, None)
        else {
            panic!("{what}: the record fill builds this table");
        };
        if let Some(reference) = reference {
            x_assert_same_flat_tables_as(&format!("{what}, one part"), &want, &reference);
        }
        let total = want.hits.len();
        assert!(total > 0, "{what}: no appends");
        // Per-wave appends at each query offset: for word size 5 there is one wave; for word sizes
        // 6 and 7 (`backbone_size > X_WAVE_CELLS`), `x_buckets_waves` processes each wave in order,
        // stopping in the first wave whose cumulative appends pass `bound`.
        let header = XHeader::new(word).expect("header");
        let wave_letters = x_wave_letters(&header, X_WAVE_CELLS);
        let wave_count = header.alphabet.div_ceil(wave_letters);
        let waves_at: Vec<Vec<usize>> = (0..wave_count)
            .map(|w| {
                let wave = x_bucket_wave(w, wave_letters, &header);
                let lo = want.starts[wave.cells.start] as usize;
                let hi = want.starts[wave.cells.end] as usize;
                let mut at = vec![0usize; letters];
                for &hit in &want.hits[lo..hi] {
                    at[hit as usize] += 1;
                }
                at
            })
            .collect();
        let waves_made_in_order = |runs: &[Vec<usize>], bound: usize| -> Option<usize> {
            let mut prior = 0usize;
            for wave_at in &waves_at {
                let wave_total: usize = wave_at.iter().sum();
                if prior + wave_total <= bound {
                    prior += wave_total;
                    continue;
                }
                return x_appends_made_in_order(wave_at, runs, bound - prior).map(|m| prior + m);
            }
            None
        };
        let first_nonempty_wave = waves_at
            .iter()
            .find(|w| w.iter().any(|&c| c > 0))
            .expect("at least one non-empty wave");
        // Each query offset's total appends across all waves.
        let mut at = vec![0usize; letters];
        for &hit in &want.hits {
            at[hit as usize] += 1;
        }
        let one = x_run_offsets(word, segments, 1);
        let (built, made) = build(1, How::Pool, Some(0));
        assert!(
            matches!(built, XBucketBuild::Built(Some(XFlatBuild::TooLarge))),
            "{what}, one part, bound 0: TooLarge"
        );
        assert_eq!(
            made,
            x_first_appends(first_nonempty_wave, &one[0]),
            "{what}, one part, bound 0: the appends made"
        );
        let mut stopped_seen = 0;
        for &parts in parts {
            let runs = x_run_offsets(word, segments, x_bucket_pieces(parts));
            assert!(runs.len() > 1, "{what}: {parts} parts in one run");
            let most = runs
                .iter()
                .map(|run| run.iter().map(|&offset| at[offset]).sum::<usize>())
                .max()
                .unwrap_or(0);
            assert!(
                most < total,
                "{what}, {parts} parts: one run makes the appends"
            );
            let firsts: usize = runs
                .iter()
                .map(|run| x_first_appends(first_nonempty_wave, run))
                .sum();
            assert!(
                firsts < total,
                "{what}, {parts} parts: each run makes its appends at one query offset"
            );
            // Each run's most appends of one query offset.
            let largest: usize = runs
                .iter()
                .map(|run| run.iter().map(|&offset| at[offset]).max().unwrap_or(0))
                .sum();
            for &how in hows {
                for bound in [0, most.saturating_sub(1), most, total - 1, total, total + 1] {
                    let what = format!(
                        "{what}, {parts} parts, {how:?}, bound {bound}, {total} appends, a run's \
                         most {most}"
                    );
                    match build(parts, how, Some(bound)) {
                        (XBucketBuild::Built(Some(XFlatBuild::TooLarge)), made) => {
                            assert!(total > bound, "{what}: TooLarge");
                            if bound == 0 {
                                assert_eq!(made, firsts, "{what}: the runs' first appends");
                            }
                            if matches!(how, How::PoolSmall) {
                                assert!(made <= bound + largest, "{what}: {made} appends made");
                            }
                        }
                        (XBucketBuild::Built(Some(XFlatBuild::Table(got))), _) => {
                            assert!(total <= bound, "{what}: a table");
                            x_assert_same_flat_tables_as(&what, &got, &want);
                        }
                        _ => panic!("{what}: no table"),
                    }
                }
            }
            let stopped = {
                let mut found = None;
                let mut prior = 0usize;
                for wave_at in &waves_at {
                    if let Some(b) = x_bound_stopped_by_another_run(wave_at, &runs) {
                        found = Some(prior + b);
                        break;
                    }
                    prior += wave_at.iter().sum::<usize>();
                }
                found
            };
            stopped_seen += usize::from(stopped.is_some());
            for bound in [0, most.saturating_sub(1), most].into_iter().chain(stopped) {
                let what = format!(
                    "{what}, {parts} parts in order, bound {bound}, {total} appends, a run's most \
                     {most}"
                );
                let (built, made) = build(parts, How::InOrder, Some(bound));
                assert!(
                    matches!(built, XBucketBuild::Built(Some(XFlatBuild::TooLarge))),
                    "{what}: TooLarge"
                );
                assert_eq!(
                    Some(made),
                    waves_made_in_order(&runs, bound),
                    "{what}: the appends made"
                );
            }
            assert!(
                waves_made_in_order(&runs, most).is_some_and(|made| made < total),
                "{what}, {parts} parts in order: the runs make the appends at a run's most"
            );
        }
        stopped_seen
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x1f83_d9ab_fb41_bd6b);
    let query = random_subject(&mut rng, 1_600, 0);
    let segments = [(2, 699), (702, 1_299), (1_303, 1_599)];
    let blosum62 = check(
        |parts, how, bound| {
            record(
                &pool,
                Blosum62Compressed,
                6,
                2100,
                &query,
                &segments,
                parts,
                how,
                bound,
            )
        },
        Some(flat_table(x_flat_of(
            Blosum62Compressed,
            6,
            2100,
            &query,
            &segments,
            X_COUNT_CHUNK,
            0,
            None,
        ))),
        6,
        query.len(),
        &segments,
        &[2, 3, 64],
        &[How::PoolSmall, How::Pool],
        "BLOSUM62",
    );
    let blosum45 = check(
        |parts, how, bound| {
            record(
                &pool,
                ScoringMatrix::Blosum45,
                6,
                2100,
                &query,
                &segments,
                parts,
                how,
                bound,
            )
        },
        Some(flat_table(x_flat_of(
            ScoringMatrix::Blosum45,
            6,
            2100,
            &query,
            &segments,
            X_COUNT_CHUNK,
            0,
            None,
        ))),
        6,
        query.len(),
        &segments,
        &[2, 3, 64],
        &[How::PoolSmall, How::Pool],
        "BLOSUM45",
    );
    assert!(
        blosum62 > 0 && blosum45 > 0,
        "a run stops on another's stop alone in {blosum62} + {blosum45} part counts"
    );
    let query = random_subject(&mut rng, 22, 0);
    let segments = [(0, 21)];
    check(
        |parts, how, bound| {
            record(
                &pool,
                Blosum62Compressed,
                5,
                -1_000_000,
                &query,
                &segments,
                parts,
                how,
                bound,
            )
        },
        None,
        5,
        query.len(),
        &segments,
        &[2],
        &[How::Pool],
        "BLOSUM62, every word a neighbor",
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175 (see
// `x_try_build_flat_by_buckets`)
// Line RG item X-bxmem-r: at word sizes 6 and 7, at the word size's threshold and at the first one
// with a PV shift above `PV_ARRAY_BTS` (`x_first_larger_pv_shift`), BLASTX's bucket fill (`u16`
// offsets, no longer declined at that shift) builds the count-and-fill builder's table with its
// offsets narrowed (`x_narrow_flat`), BLOSUM62's (`x_bx_buckets_on`) and BLOSUM45's
// (`x_bx_buckets_with`), at one part and in 3 and 5 parts on a pool of 4 threads.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn blastx_bucket_fill_at_word_sizes_six_and_seven_is_the_count_and_fill_build() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x5f1d_36f1_510e_527f);
    let query = random_subject(&mut rng, 2_000, 0);
    let segments = [(0, 899), (903, 1_999)];
    for (matrix, word, base) in [
        (ScoringMatrix::Blosum62, 6, 2100),
        (ScoringMatrix::Blosum62, 7, 2025),
        (ScoringMatrix::Blosum45, 6, 2100),
        (ScoringMatrix::Blosum45, 7, 2025),
    ] {
        let reference = |threshold: i32| {
            x_narrow_flat(flat_table(match matrix {
                ScoringMatrix::Blosum62 => {
                    x_try_build_flat_in_chunks(word, threshold, &query, &segments, X_COUNT_CHUNK, 0)
                }
                _ => x_try_build_flat_of(matrix, word, threshold, &query, &segments, X_COUNT_CHUNK),
            }))
        };
        let larger = x_first_larger_pv_shift(base, |threshold| reference(threshold).pv_array_bts);
        for threshold in [base, larger] {
            let build = |parts: usize| match (matrix, word) {
                (ScoringMatrix::Blosum62, 6) => {
                    x_bx_buckets_unpooled::<6>(threshold, &query, &segments, parts)
                }
                (ScoringMatrix::Blosum62, _) => {
                    x_bx_buckets_unpooled::<7>(threshold, &query, &segments, parts)
                }
                _ => x_bx_buckets_with::<_, u16, [u8], X_COUNT_CHUNK>(
                    matrix,
                    word,
                    threshold,
                    &query,
                    &segments,
                    false,
                    parts,
                    None,
                    |word| word,
                ),
            };
            let want = reference(threshold);
            assert!(
                !want.hits.is_empty(),
                "{matrix:?} word {word} threshold {threshold}"
            );
            for parts in [1, 3, 5] {
                let what = format!("{matrix:?} word {word} threshold {threshold} in {parts} parts");
                let XBucketBuild::Built(Some(XFlatBuild::Table(got))) =
                    pool.install(|| build(parts))
                else {
                    panic!("{what}: BLASTX's bucket fill builds this table");
                };
                assert_eq!(got.word_length, want.word_length, "{what}");
                assert_eq!(got.pv_array_bts, want.pv_array_bts, "{what}");
                assert_eq!(got.longest_chain, want.longest_chain, "{what}");
                assert!(got.pv == want.pv, "{what}: pv differs");
                assert!(got.starts == want.starts, "{what}: starts differ");
                assert!(got.hits == want.hits, "{what}: hits differ");
            }
        }
    }
}

// No NCBI counterpart: the bound on the appends of BLASTX's bucket fill in parts
// (`x_bx_buckets_with`, `x_max_bx_bucket_appends`; line RG item Q-BANK=B, review 1; line RG item
// X-bxmem-r, review 2; line RG-X item X-cell, PR review), BLOSUM62's (`u16`) and BLOSUM45's
// (`i32`), in 1, 2, 3 and 64 parts (`x_bucket_pieces` pieces): `TooLarge` exactly when the appends
// pass the bound, else the one-part table, and where the parts stop. The bounds: none; 0; one below
// a piece's most appends (that piece passes it alone); a piece's most, which no piece passes alone;
// one below, at and one above the appends. At one part the appends made at `TooLarge` are the serial
// fill's at its stop (`x_appends_made_in_order` of the one run). In more, each part's chunks hold at
// most the bound and one query offset's appends, whichever pieces it takes (at
// `x_max_bx_bucket_appends` that keeps their `u32` indices:
// `the_appends_bounds_keep_the_records_doubling_inside_isize`); at 0 each part stops at the first
// query offset with appends of its first piece with any, and makes none in its later pieces. Then,
// in 2, 3 and 64 parts, the pieces taken one after another by one part (`x_in_order`), with a report
// to `appended` after each query offset with appends (`CHUNK` 1) and with none before
// `X_COUNT_CHUNK` appends (its chunks alone stop it): exactly the serial fill's appends at its stop,
// at 0, one below a piece's most and a piece's most. (A part tested on each piece's appends alone
// passes this last bound with all the build's appends.)
#[test]
fn blastx_bucket_fill_in_parts_stops_exactly_where_the_appends_pass_the_bound() {
    // `build`'s `true`: a report after each query offset with appends (`CHUNK` 1), else every
    // `X_COUNT_CHUNK` appends.
    fn check<H: XQueryOffset + Send>(
        build: impl Fn(usize, bool, Option<usize>) -> XBucketBuild<H> + Sync,
        letters: usize,
        segments: &[(i32, i32)],
        what: &str,
    ) {
        let XBucketBuild::Built(Some(XFlatBuild::Table(want))) = build(1, false, None) else {
            panic!("{what}: BLASTX's bucket fill builds this table");
        };
        let total = want.hits.len();
        assert!(total > 0, "{what}: no appends");
        // Each query offset's appends: the table's hits at it.
        let mut at = vec![0usize; letters];
        for &hit in &want.hits {
            at[hit.offset() as usize] += 1;
        }
        // The most appends of one query offset; the query offsets in order (the one-part run).
        let offset_most = at.iter().copied().max().unwrap_or(0);
        let serial = x_run_offsets(5, segments, 1);
        for parts in [1, 2, 3, 64] {
            let runs = x_run_offsets(5, segments, x_bucket_pieces(parts));
            let most = runs
                .iter()
                .map(|run| run.iter().map(|&offset| at[offset]).sum::<usize>())
                .max()
                .unwrap_or(0);
            let firsts: usize = runs.iter().map(|run| x_first_appends(&at, run)).sum();
            assert!(
                firsts < total,
                "{what}, {parts} parts: each run makes its appends at one query offset"
            );
            for bound in [0, most.saturating_sub(1), most, total - 1, total, total + 1] {
                let what = format!(
                    "{what}, {parts} parts, bound {bound}, {total} appends, a run's most {most}"
                );
                match x_and_appends_at_too_large(|| build(parts, false, Some(bound))) {
                    (XBucketBuild::Built(Some(XFlatBuild::TooLarge)), made) => {
                        assert!(total > bound, "{what}: TooLarge");
                        assert!(
                            made <= parts * (bound + offset_most),
                            "{what}: {made} appends made; each part's chunks hold at most the \
                             bound and one query offset's ({offset_most})"
                        );
                        if parts == 1 {
                            assert_eq!(
                                Some(made),
                                x_appends_made_in_order(&at, &serial, bound),
                                "{what}: the serial fill's appends at its stop"
                            );
                        } else if bound == 0 {
                            assert!(
                                made > 0 && made <= firsts,
                                "{what}: {made} appends made, at most a first query offset's \
                                 per part (the runs' firsts {firsts})"
                            );
                        }
                    }
                    (XBucketBuild::Built(Some(XFlatBuild::Table(got))), _) => {
                        assert!(total <= bound, "{what}: a table");
                        assert!(got.starts == want.starts, "{what}: starts");
                        assert!(got.hits == want.hits, "{what}: hits");
                        assert!(got.pv == want.pv, "{what}: pv");
                        assert_eq!(got.longest_chain, want.longest_chain, "{what}");
                        assert_eq!(got.pv_array_bts, want.pv_array_bts, "{what}");
                    }
                    _ => panic!("{what}: no table"),
                }
            }
            if parts == 1 {
                continue;
            }
            assert!(
                most < total,
                "{what}, {parts} parts: one run makes the appends"
            );
            for one in [true, false] {
                for bound in [0, most.saturating_sub(1), most] {
                    let what = format!(
                        "{what}, {parts} parts in order (report every {} appends), bound {bound}, \
                         {total} appends, a run's most {most}",
                        if one { 1 } else { X_COUNT_CHUNK }
                    );
                    let (built, made) = x_in_order(|| build(parts, one, Some(bound)));
                    assert!(
                        matches!(built, XBucketBuild::Built(Some(XFlatBuild::TooLarge))),
                        "{what}: TooLarge"
                    );
                    assert_eq!(
                        Some(made),
                        x_appends_made_in_order(&at, &serial, bound),
                        "{what}: the serial fill's appends at its stop"
                    );
                }
            }
            assert!(
                x_appends_made_in_order(&at, &serial, most).is_some_and(|made| made < total),
                "{what}, {parts} parts in order: the part stops before the build's appends at a \
                 run's most"
            );
        }
    }
    let mut rng = Random::xorshift(0x5be0_cd19_137e_2179);
    let query = random_subject(&mut rng, 1_600, 0);
    let segments = [(0, 799), (803, 1_599)];
    check(
        |parts, one, bound| {
            if one {
                x_bx_buckets_with::<_, u16, [u8; 5], 1>(
                    Blosum62Compressed,
                    5,
                    1100,
                    &query,
                    &segments,
                    false,
                    parts,
                    bound,
                    |word| word.try_into().expect("a word of 5 letters"),
                )
            } else {
                x_bx_buckets_with::<_, u16, [u8; 5], X_COUNT_CHUNK>(
                    Blosum62Compressed,
                    5,
                    1100,
                    &query,
                    &segments,
                    false,
                    parts,
                    bound,
                    |word| word.try_into().expect("a word of 5 letters"),
                )
            }
        },
        query.len(),
        &segments,
        "BLOSUM62",
    );
    check(
        |parts, one, bound| {
            if one {
                x_bx_buckets_with::<_, i32, [u8], 1>(
                    ScoringMatrix::Blosum45,
                    5,
                    1100,
                    &query,
                    &segments,
                    false,
                    parts,
                    bound,
                    |word| word,
                )
            } else {
                x_bx_buckets_with::<_, i32, [u8], X_COUNT_CHUNK>(
                    ScoringMatrix::Blosum45,
                    5,
                    1100,
                    &query,
                    &segments,
                    false,
                    parts,
                    bound,
                    |word| word,
                )
            }
        },
        query.len(),
        &segments,
        "BLOSUM45",
    );
}

// Item SC9b (2) of line NP: BLASTX's table of a unit built in parts on a pool (`x_flat_in_parts`,
// BLOSUM62's with `u16` offsets written by the stripes, SC9d; word size 5's by the bucket fill in
// parts, SC9e) is the one-part
// build's, slot for slot, for each word size and for BLOSUM62 and another matrix, on segments of
// one query; also a query past `X_U16_LETTERS`. Each table is given back to the pool
// with values no table holds, so that the builds after it take vectors
// whose entries they must all write (the pool is process-wide: other tests' vectors may be taken).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn blastx_tables_built_in_parts_are_the_one_part_tables() {
    // The table's fields, and whether its offsets are `u16`.
    type Fields = ((i32, i32, i32, Vec<u32>, Vec<u32>, Vec<u32>, i32), bool);
    fn fields(built: Option<Result<XBxCompressedLookup, NativeError>>) -> Fields {
        fn of<H: XQueryOffset>(
            table: &mut XFlatCompressedLookup<H>,
            poison: H,
            narrow: bool,
        ) -> Fields {
            let fields = (
                table.word_length,
                table.pv_array_bts,
                table.compressed_alphabet_size,
                table.starts.clone(),
                table.hits.iter().map(|&q| q.offset()).collect(),
                table.pv.clone(),
                table.longest_chain,
            );
            table.starts.fill(u32::MAX);
            table.hits.fill(poison);
            table.pv.fill(u32::MAX);
            (fields, narrow)
        }
        match built {
            Some(Ok(XBxCompressedLookup::Flat(mut table))) => {
                let got = of(&mut table, u16::MAX, true);
                x_give_back_flat(&mut table);
                got
            }
            Some(Ok(XBxCompressedLookup::Wide(mut table))) => {
                let got = of(&mut table, i32::MIN, false);
                x_give_back_wide_flat(&mut table);
                got
            }
            _ => panic!("a flat table"),
        }
    }
    let build = |matrix: ScoringMatrix, word: usize, query: &[u8], parts: usize| {
        let scaled = x_compressed_scaled_threshold(match word {
            5 => 11.0,
            6 => 21.0,
            _ => 20.25,
        });
        let segments = [(3, 1_499), (1_501, 2_998), (3_001, 4_399)];
        match (matrix, word) {
            (ScoringMatrix::Blosum62, 5) => {
                x_bx_build_compressed_lookup::<5>(scaled, query, &segments, parts)
            }
            (ScoringMatrix::Blosum62, 6) => {
                x_bx_build_compressed_lookup::<6>(scaled, query, &segments, parts)
            }
            (ScoringMatrix::Blosum62, _) => {
                x_bx_build_compressed_lookup::<7>(scaled, query, &segments, parts)
            }
            _ => x_bx_build_compressed_lookup_of(matrix, word, scaled, query, &segments, parts),
        }
    };
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let query = random_subject(&mut rng, 4_400, 0);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    for matrix in [ScoringMatrix::Blosum62, ScoringMatrix::Blosum45] {
        for word in 5..=7 {
            let want = fields(build(matrix, word, &query, 1));
            // `u16` offsets: the bucket fill at every word size (line RG item X-bxmem-r).
            assert!(want.1, "{matrix:?} word {word}: u16 offsets");
            for parts in [2, 3, 5, 2] {
                let got = pool.install(|| fields(build(matrix, word, &query, parts)));
                assert!(
                    got == want,
                    "{matrix:?} word {word} in {parts} parts: not the one-part table"
                );
            }
        }
    }
    let long = random_subject(&mut rng, X_U16_LETTERS + 2_000, 0);
    let all = [(0, long.len() as i32 - 2)];
    let wide = |parts| fields(x_bx_build_compressed_lookup::<6>(2100, &long, &all, parts));
    let want = wide(1);
    assert!(
        pool.install(|| wide(3)) == want,
        "a query past X_U16_LETTERS in 3 parts"
    );
}

// BLASTX's pool, `i32` offsets (its query batches of more than `X_U16_LETTERS`
// letters): a table built on vectors another table and another build left (smaller and
// larger tables in turn, two alive at once) equals the table built without the pool, in every
// field. The pool is process-wide, so other tests' vectors may be among those taken.
#[test]
fn pooled_wide_flat_tables_equal_the_unpooled_ones_on_kept_vectors() {
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let build = |query: &[u8], pooled: bool| {
        let locations = [(0, query.len() as i32 - 1)];
        let fill = XRecordFill {
            pooled,
            ..XRecordFill::default()
        };
        match x_buckets_on(5, 1100, query, &locations, fill) {
            XBucketBuild::Built(Some(XFlatBuild::Table(table))) => table,
            _ => panic!("the bucket fill builds this table"),
        }
    };
    let mut alive = None;
    for (round, length) in [3_000, 40, 9_000, 200, 20_000, 7, 1_500, 20_000]
        .into_iter()
        .enumerate()
    {
        let query = random_subject(&mut rng, length, 0);
        let want = build(&query, false);
        let got = build(&query, true);
        x_assert_same_flat_tables(&got, &want);
        assert_eq!(got.pv, want.pv, "round {round}");
        assert_eq!(got.hits, want.hits, "round {round}");
        assert_eq!(got.starts, want.starts, "round {round}");
        assert_eq!(got.longest_chain, want.longest_chain, "round {round}");
        assert_eq!(got.pv_array_bts, want.pv_array_bts, "round {round}");
        match round % 3 {
            0 => {
                if let Some(mut kept) = alive.replace(got) {
                    x_give_back_wide_flat(&mut kept);
                }
            }
            // Values no table holds: the build must write every entry it keeps (starts, hits)
            // and clear the PV array.
            _ => {
                let mut poisoned = got;
                poisoned.starts.fill(u32::MAX);
                poisoned.hits.fill(-7);
                poisoned.pv.fill(u32::MAX);
                x_give_back_wide_flat(&mut poisoned);
            }
        }
    }
    if let Some(mut kept) = alive {
        x_give_back_wide_flat(&mut kept);
    }
}

// BLASTX's pool: a set comes back only against one lent, so tables built without the pool
// do not grow it; it holds at most as many sets as were lent at once.
#[test]
fn the_flat_pool_keeps_only_sets_it_lent() {
    let set = |n: usize| XFlatTableVectors::<u16> {
        starts: vec![0; n],
        hits: Vec::new(),
        pv: Vec::new(),
    };
    let mut pool = XFlatPool {
        kept: Vec::new(),
        lent: 0,
    };
    assert!(pool.take_back(set(1)).is_err(), "nothing lent");
    assert!(pool.kept.is_empty());
    let first = pool.lend();
    let second = pool.lend();
    assert!(first.starts.is_empty() && second.starts.is_empty());
    assert!(pool.take_back(set(2)).is_ok());
    assert!(pool.take_back(set(3)).is_ok());
    assert!(pool.take_back(set(4)).is_err(), "both sets are back");
    assert_eq!(pool.kept.len(), 2);
    assert_eq!(
        pool.lend().starts.len(),
        3,
        "the last one back goes out first"
    );
    assert_eq!((pool.kept.len(), pool.lent), (1, 1));
}

// No NCBI counterpart: the oracle of `x_cursor_prefix`, the serial loop it replaced (line RG item X
// 3a, R5 F5): the bucket starts summed over the runs, then each bucket's cursors run by run.
fn serial_cursor_prefix(runs: &mut [Vec<u32>], buckets: usize) -> (Vec<u32>, usize) {
    let mut bucket_starts = vec![0u32; buckets + 1];
    for cursors in runs.iter() {
        for (start, &first) in bucket_starts.iter_mut().zip(cursors) {
            *start += first;
        }
    }
    let largest = bucket_starts
        .windows(2)
        .map(|pair| (pair[1] - pair[0]) as usize)
        .max()
        .unwrap_or(0);
    for b in 0..buckets {
        let mut end = bucket_starts[b];
        for cursors in runs.iter_mut() {
            end += cursors[b + 1] - cursors[b];
            cursors[b] = end;
        }
    }
    (bucket_starts, largest)
}

// No NCBI counterpart: T6 of line RG item X 3a R5 (F5). The cursor prefix by bucket ranges gives
// the serial loop's integers (cursors, `bucket_starts`, the largest bucket) for 1-40 runs, 1-3000
// buckets and 1-17 ranges (more ranges than buckets included): in order on one thread, on a gang
// of 4, and range by range in reverse order on one thread, where a range that read the next
// range's first bucket after that range wrote it (not the copied column) would differ.
#[test]
fn the_cursor_prefix_by_bucket_ranges_is_the_serial_prefix() {
    let mut rng = Random::xorshift(0x5eed_f5f5_2026_1207);
    // (runs, buckets, ranges)
    let mut cases = vec![
        (1, 1, 1),
        (3, 1, 17),
        (2, 5, 17),
        (40, 16, 17),
        (7, 17, 17),
        (5, 3000, 1),
    ];
    for _ in 0..40 {
        let buckets = if rng.below(4) == 0 {
            1 + rng.below(20)
        } else {
            1 + rng.below(3000)
        };
        cases.push((1 + rng.below(40), buckets, 1 + rng.below(17)));
    }
    for (runs, buckets, ranges) in cases {
        let made: Vec<Vec<u32>> = (0..runs)
            .map(|_| {
                let mut cursors = vec![0u32; buckets + 1];
                for b in 0..buckets {
                    let count = if rng.below(3) == 0 { 0 } else { rng.below(50) };
                    cursors[b + 1] = cursors[b] + count as u32;
                }
                cursors
            })
            .collect();
        let mut want_runs = made.clone();
        let (want_starts, want_largest) = serial_cursor_prefix(&mut want_runs, buckets);
        let label = format!("runs {runs}, buckets {buckets}, ranges {ranges}");
        for gang in [1, 4] {
            let mut got_runs = made.clone();
            let mut got_starts = vec![0u32; buckets + 1];
            let got_largest = XBucketPasses::with_gang(gang, |passes| {
                let runs = got_runs.iter_mut().map(|cursors| &mut cursors[..]);
                x_cursor_prefix(runs, &mut got_starts, ranges, passes)
            });
            assert_eq!(got_starts, want_starts, "starts, gang {gang}, {label}");
            assert_eq!(got_runs, want_runs, "cursors, gang {gang}, {label}");
            assert_eq!(got_largest, want_largest, "largest, gang {gang}, {label}");
        }
        let mut got_runs = made.clone();
        let mut got_starts = vec![0u32; buckets + 1];
        let runs = got_runs.iter_mut().map(|cursors| &mut cursors[..]);
        let prefix = XCursorPrefix::new(runs, &mut got_starts, ranges);
        let mut got_largest = 0;
        for range in (0..prefix.ranges()).rev() {
            // SAFETY: each range once, one at a time.
            got_largest = got_largest.max(unsafe { prefix.range(range) });
        }
        drop(prefix);
        assert_eq!(got_starts, want_starts, "starts, reverse, {label}");
        assert_eq!(got_runs, want_runs, "cursors, reverse, {label}");
        assert_eq!(got_largest, want_largest, "largest, reverse, {label}");
    }
}

// No NCBI counterpart: pins that `x_buckets_waves` empties `record_pool` before the last wave's
// partition starts (so no idle task's unclaimed `XRecord` and `kept_blocks` remain resident beside
// `hits` at peak), including when a collector returns an unclaimed record on drop.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn waved_record_fill_empties_record_pool_before_last_partition() {
    // Direct collector check: an unclaimed task returns its record (with kept_blocks) to the pool.
    let pool: XRecordPool<64> = Mutex::new(Vec::new());
    let out: XWorkerOut<64> = Mutex::new(Vec::new());
    let mut rec = XRecord::<64>::new(64);
    for i in 0..200u32 {
        rec.one(i);
    }
    // A wave before the last reads its record by one run and keeps it in the pool with its
    // emptied blocks (`x_read_record_end::<_, true>`).
    let read = XReadRecord::new::<true>(rec, Vec::new(), 1, None);
    let mut run = read.run_read::<true>(200, x_read_page_bytes(), None);
    run.pop(200, |_| {});
    assert_eq!(run.finish(), 0);
    assert!(read.run_done());
    assert!(x_read_record_end::<64, true>(&read, &pool, 0).is_none());
    assert!(
        !x_lock(&pool)[0].0.kept_blocks.is_empty(),
        "the read keeps emptied blocks"
    );
    {
        let _unclaimed = XWorkerCollector::new(&pool, &out, 64, 0);
    }
    assert_eq!(
        x_lock(&pool).len(),
        1,
        "unclaimed collector returns record to pool"
    );
    assert!(x_lock(&out).is_empty());

    // End-to-end waved builds at word size 6: `record_pool` is emptied before the last partition.
    let thread_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x2c1b_3c6d_5e8f_9a01);
    for (len, parts) in [(12, 4), (40, 8), (300, 4)] {
        let query = random_subject(&mut rng, len, 0);
        let segments = [(0, query.len() as i32 - 1)];
        let fill = XRecordFill {
            parts,
            ..XRecordFill::default()
        };
        let pool_len = thread_pool.install(|| {
            X_LAST_PARTITION_POOL_LEN.with(|v| v.set(usize::MAX));
            let built = x_buckets_with::<_, 64, X_COUNT_CHUNK>(
                Blosum62Compressed,
                6,
                1600,
                &query,
                &segments,
                fill,
                None,
            );
            assert!(matches!(
                built,
                XBucketBuild::Built(Some(XFlatBuild::Table(_)))
            ));
            X_LAST_PARTITION_POOL_LEN.with(std::cell::Cell::get)
        });
        assert_eq!(
            pool_len, 0,
            "record_pool must be empty when last partition starts (len={len}, parts={parts})"
        );
    }
}

// No NCBI counterpart: pins that `x_bp_buckets_in_pool` builds multi-block tables via the 4 B
// record fill and reuses kept `XRecord` buffers via `XSegmentPool` across blocks: the second build
// takes the buffers the first kept (a build that made its own would leave only new addresses in the
// pool, made while the kept ones were still held there) and keeps them again. As built and as with
// an allocator other than 64-bit glibc's (`X_TEST_UNMAPPED`: macOS's, Windows'), where a record's
// first block grows from the caller's count (`x_mapped_record_entries` 0): a worker of the second
// build that records more than the buffer it took holds (the split of the runs between the workers
// changes from build to build) grows it, and the allocator may move it, so each kept buffer is
// followed through the moves of its growth (`X_FIRST_BLOCK_MOVES`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn bp_buckets_in_pool_reuses_segment_pool_across_blocks() {
    let mut rng = Random::xorshift(0x71a2_9c3d_4e5f_6071);
    let query = random_subject(&mut rng, 80, 0);
    let segments = [(0, query.len() as i32 - 1)];
    let Some(XFlatBuild::Table(want)) =
        x_try_build_flat_compressed_lookup(5, 1100, &query, &segments)
    else {
        panic!("serial flat table expected");
    };
    for unmapped in [false, true] {
        // On this thread, the pool's slot zero (`with_search_pool`), where the builds count their
        // records' first room (`x_buckets_one_wave`).
        let _unmapped = XRefusingHere::new(usize::MAX, unmapped);
        let seg_pool = XSegmentPool::default();
        let spare = XFlatSpare::default();
        let args = XFlatArgs {
            mode: XLkpFlat::On,
            spare: Some(&spare),
            segments: Some(&seg_pool),
            ..XFlatArgs::default()
        };
        crate::utils::threading::with_search_pool(2, "blastp", |pool| {
            let Some(Some(XFlatBuild::Table(first))) = x_bp_buckets_in_pool(
                ScoringMatrix::Blosum62,
                5,
                1100,
                &query,
                &segments,
                pool,
                args,
            ) else {
                panic!("unmapped {unmapped}: first block should build via 4 B record fill");
            };
            x_assert_same_flat_tables(&first, &want);
            let kept = || -> Vec<(usize, usize)> {
                let kept = seg_pool.records.lock().unwrap();
                kept.iter()
                    .map(|(seg, _)| (seg.as_ptr() as usize, seg.capacity()))
                    .collect()
            };
            let (kept_after_first, rooms): (Vec<usize>, Vec<usize>) = kept().into_iter().unzip();
            assert!(
                !kept_after_first.is_empty(),
                "unmapped {unmapped}: the block should keep its record buffers: \
                 {kept_after_first:?}"
            );
            assert!(
                !unmapped || rooms.iter().all(|&room| room < X_RECORD_BLOCK),
                "as with another allocator, a record's first block grows from the caller's \
                 count, not a whole block: {rooms:?}"
            );
            let first_starts = first.starts.as_ptr() as usize;
            let first_hits = first.hits.as_ptr() as usize;
            spare.give(first, None);
            *x_lock(&X_FIRST_BLOCK_MOVES) = Some(Vec::new());
            let second = x_bp_buckets_in_pool(
                ScoringMatrix::Blosum62,
                5,
                1100,
                &query,
                &segments,
                pool,
                args,
            );
            let moves = x_lock(&X_FIRST_BLOCK_MOVES).take().unwrap_or_default();
            let Some(Some(XFlatBuild::Table(second))) = second else {
                panic!("unmapped {unmapped}: second block should build via 4 B record fill");
            };
            x_assert_same_flat_tables(&second, &want);
            assert_eq!(second.starts.as_ptr() as usize, first_starts);
            assert_eq!(second.hits.as_ptr() as usize, first_hits);
            let kept_after_second: Vec<usize> = kept().into_iter().map(|(at, _)| at).collect();
            // Each kept buffer where its growth in the second build left it, its moves in order.
            let moved: Vec<usize> = kept_after_first
                .iter()
                .map(|&at| {
                    moves
                        .iter()
                        .fold(at, |at, &(from, to)| if from == at { to } else { at })
                })
                .collect();
            assert!(
                moved.iter().all(|at| kept_after_second.contains(at)),
                "unmapped {unmapped}: the second build should take the kept record buffers and \
                 keep them again: {kept_after_first:?} (moved to {moved:?}) -> \
                 {kept_after_second:?}"
            );
            Ok(())
        })
        .expect("test pool");
    }
}

// No NCBI counterpart: pins `XSegmentPool::keep_records` (3a R5, keep bound; RG-X 3a hs16): every
// record buffer a block returns is kept with its extent (none is unmapped while the next block maps
// as many), and the next block's records (`x_new_worker_record`, which pops from the back) take
// those of the largest extents first.
#[test]
fn keep_records_keeps_every_buffer_and_gives_the_largest_extents_first() {
    let pool = XSegmentPool::default();
    let extents = [2usize, 4, 0, 3, 1];
    let mut given: Vec<XFirst> = extents
        .iter()
        .map(|&extent| {
            let mut buffer = Vec::with_capacity(16 + extent);
            buffer.extend([extent as u32; 3]);
            (buffer, extent)
        })
        .collect();
    let at = |extent: usize| {
        let i = extents.iter().position(|&e| e == extent).unwrap();
        given[i].0.as_ptr() as usize
    };
    let want: Vec<(usize, usize)> = [4, 3, 2, 1, 0].iter().map(|&e| (at(e), e)).collect();
    given.insert(2, (Vec::new(), 9));
    pool.keep_records(given);
    let mut kept = pool.take_all();
    let taken: Vec<(usize, usize)> = std::iter::from_fn(|| kept.pop())
        .map(|(buffer, extent)| (buffer.as_ptr() as usize, extent))
        .collect();
    assert_eq!(
        taken, want,
        "every buffer kept with its extent, taken back largest extent first"
    );
}

// No NCBI counterpart: pins the two lists of `XSegmentPool` (3a R5, take path): record first
// blocks kept by `keep_records` are taken back with no advice (`x_record_block` gave it when it
// mapped them), a kept segment of appends is emptied and given it once when records take it, `take`
// gives the appends no record block, and each `keep*` leaves only its own build's buffers.
#[test]
fn segment_pool_gives_records_their_blocks_with_no_advice_and_advises_segments_once() {
    use std::cell::Cell;
    use std::rc::Rc;
    let asked = Rc::new(Cell::new(0usize));
    let pool = XSegmentPool::default();
    let blocks = vec![
        (x_record_block(64).expect("room"), 0),
        (x_record_block(64).expect("room"), 0),
    ];
    X_ADVICE_HOOK.set(Some(Box::new({
        let asked = asked.clone();
        move || asked.set(asked.get() + 1)
    })));
    pool.keep_records(blocks);
    let to_appends = pool.take(0).is_some();
    let records = pool.take_all();
    let records_asked = asked.get();
    pool.keep_records(records);
    pool.keep(vec![vec![7u32; 10]], 1);
    let records_after_keep = pool.records.lock().unwrap().len();
    let from_segments = pool.take_all();
    let segments_asked = asked.get() - records_asked;
    pool.keep(vec![vec![7u32; 10]], 1);
    pool.keep_records(from_segments.clone());
    let segments_after_keep_records = pool.segments.lock().unwrap().len();
    X_ADVICE_HOOK.set(None);
    assert!(!to_appends, "the appends take no record block");
    assert_eq!(records_asked, 0, "record blocks are taken with no advice");
    assert_eq!(
        records_after_keep, 0,
        "keep drops the record blocks kept before"
    );
    assert_eq!(
        (
            from_segments.len(),
            from_segments[0].0.is_empty(),
            from_segments[0].1,
            segments_asked
        ),
        (1, true, 0, 1),
        "a segment of appends is emptied and advised once"
    );
    assert_eq!(
        segments_after_keep_records, 0,
        "keep_records drops the segments kept before"
    );
}

/// `build` on a pool of `threads` threads, each of which refuses the flat builders' allocations of
/// at least `limit` bytes (`X_TEST_REFUSED_BYTES`) and, where `unmapped`, builds as with an
/// allocator other than 64-bit glibc's (`X_TEST_UNMAPPED`): the pool's start handler sets the
/// seams on each of its threads (the test's own thread never has them).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) fn x_refusing<R: Send>(
    limit: usize,
    unmapped: bool,
    threads: usize,
    build: impl FnOnce() -> R + Send,
) -> R {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .start_handler(move |_| {
            X_TEST_REFUSED_BYTES.set(limit);
            X_TEST_UNMAPPED.set(unmapped);
        })
        .build()
        .expect("test pool")
        .install(build)
}

// Item X-wasmcell of line RG-X: where the allocator refuses a vector of the serial builders
// (count and fill, `x_flat_of`), of the record fill (one wave at word size 5, waves at 6; its
// record's blocks, its offsets' appends, its starts, hits, PV and scratch) or of BLASTX's bucket
// fill (its chunks, starts, hits and PV), the build ends `OutOfMemory`: no panic, not `TooLarge`.
// At each limit of the seam (`X_TEST_REFUSED_BYTES`) from 4 bytes to 64 MiB, at 1 and 3 parts,
// the outcome is `OutOfMemory` or the count-and-fill table; at 4 bytes `OutOfMemory`, with no
// limit the table. The record fill in blocks of 64 entries with its starts from a spare
// (`XFlatSpare`, LOSAT_X_BPLKPFLAT) meets the refusal past its blocks: at 1 KiB (its offsets'
// appends), `OutOfMemory`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_allocation_ends_the_serial_and_bucket_builds_out_of_memory() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    let query = random_subject(&mut rng, 600, 0);
    let segments = [(0, 299), (303, 599)];
    let (mut refused_seen, mut built_seen) = (0usize, 0usize);
    for (word, threshold) in [(5, 1100), (6, 2100)] {
        let want = flat_table(x_try_build_flat_in_chunks(
            word,
            threshold,
            &query,
            &segments,
            X_COUNT_CHUNK,
            0,
        ));
        let backbone_size = XHeader::new(word).expect("word size").backbone_size;
        for parts in [1, 3] {
            let builds: [(&str, &(dyn Fn() -> Option<XFlatBuild> + Sync)); 4] = [
                ("count and fill", &|| {
                    x_try_build_flat_in_chunks(word, threshold, &query, &segments, X_COUNT_CHUNK, 0)
                }),
                ("record fill", &|| {
                    let fill = XRecordFill {
                        parts,
                        ..XRecordFill::default()
                    };
                    match x_buckets_with::<_, X_RECORD_BLOCK, X_COUNT_CHUNK>(
                        Blosum62Compressed,
                        word,
                        threshold,
                        &query,
                        &segments,
                        fill,
                        None,
                    ) {
                        XBucketBuild::Built(built) => built,
                        XBucketBuild::Declined => panic!("the record fill declines this query"),
                    }
                }),
                ("small blocks on a spare", &|| {
                    let spare = XFlatSpare(Mutex::new((
                        Vec::with_capacity(backbone_size + 1),
                        Vec::new(),
                        Vec::new(),
                    )));
                    let fill = XRecordFill {
                        parts,
                        spare: Some(&spare),
                        ..XRecordFill::default()
                    };
                    match x_buckets_with::<_, 64, X_COUNT_CHUNK>(
                        Blosum62Compressed,
                        word,
                        threshold,
                        &query,
                        &segments,
                        fill,
                        None,
                    ) {
                        XBucketBuild::Built(built) => built,
                        XBucketBuild::Declined => panic!("the record fill declines this query"),
                    }
                }),
                (
                    "BLASTX's bucket fill",
                    &|| match x_bx_buckets_with::<_, i32, [u8], X_COUNT_CHUNK>(
                        Blosum62Compressed,
                        word,
                        threshold,
                        &query,
                        &segments,
                        false,
                        parts,
                        None,
                        |letters| letters,
                    ) {
                        XBucketBuild::Built(built) => built,
                        XBucketBuild::Declined => panic!("BLASTX's fill declines this query"),
                    },
                ),
            ];
            for (name, build) in builds {
                for limit in (1..=13).map(|k| 1usize << (2 * k)).chain([usize::MAX]) {
                    let what = format!("word {word}, {name} in {parts} parts, limit {limit}");
                    // Where the outcome is known: every vector refused, none refused, and the
                    // small blocks' offsets refused past them.
                    let refused = match limit {
                        4 => Some(true),
                        1024 if name == "small blocks on a spare" => Some(true),
                        usize::MAX => Some(false),
                        _ => None,
                    };
                    match x_refusing(limit, false, parts, build).expect("word sizes 5 and 6") {
                        XFlatBuild::Table(built) => {
                            assert_ne!(refused, Some(true), "{what}: a table");
                            x_assert_same_flat_tables_as(&what, &built, &want);
                            built_seen += 1;
                        }
                        XFlatBuild::OutOfMemory => {
                            assert_ne!(refused, Some(false), "{what}: out of memory");
                            refused_seen += 1;
                        }
                        XFlatBuild::TooLarge => panic!("{what}: too large"),
                    }
                }
            }
        }
    }
    assert!(refused_seen > 0 && built_seen > 0);
}

// Item X-wasmcell of line RG-X: with an allocator that maps no first room (WebAssembly's,
// `X_TEST_UNMAPPED`), BLASTX's arena (`XBxArena::add_slab`) grows from a first unit, and a
// build in waves grows its hits by each later wave's (`x_buckets_waves`); where the allocator
// refuses that growth, the build ends `OutOfMemory`. The limit is the growth's own size: one byte
// above it the same build is the count-and-fill table, so that the refused allocation is of exactly
// that many bytes, and every other vector of the build is smaller (the asserts of each test), so
// the refusal is that growth's (were it infallible, the build would be the table).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_refused_at(
    what: &str,
    limit: usize,
    want: &XFlatCompressedLookup,
    build: &(dyn Fn() -> Option<XFlatBuild> + Sync),
) {
    for (limit, refused) in [(limit, true), (limit + 1, false)] {
        let what = format!("{what}, limit {limit}");
        match (
            x_refusing(limit, true, 1, build).expect("word size"),
            refused,
        ) {
            (XFlatBuild::OutOfMemory, true) => {}
            (XFlatBuild::Table(built), false) => {
                x_assert_same_flat_tables_as(&what, &built, want);
            }
            _ => panic!("{what}: the outcome"),
        }
    }
}

/// A `u16` build with its offsets as `i32`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_wide_offsets(built: XFlatBuild<u16>) -> XFlatBuild {
    match built {
        XFlatBuild::Table(t) => XFlatBuild::Table(XFlatCompressedLookup {
            word_length: t.word_length,
            compressed_alphabet_size: t.compressed_alphabet_size,
            reciprocal_alphabet_size: t.reciprocal_alphabet_size,
            longest_chain: t.longest_chain,
            pv: t.pv,
            pv_array_bts: t.pv_array_bts,
            scaled_compress_table_u8: t.scaled_compress_table_u8,
            starts: t.starts,
            hits: t.hits.iter().map(|&hit| i32::from(hit)).collect(),
        }),
        XFlatBuild::TooLarge => XFlatBuild::TooLarge,
        XFlatBuild::OutOfMemory => XFlatBuild::OutOfMemory,
    }
}

/// The query and segments of the growth tests (`x_refused_at`), as the refusal sweep's.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_growth_query() -> (Vec<u8>, [(i32, i32); 2]) {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    (random_subject(&mut rng, 600, 0), [(0, 299), (303, 599)])
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_blastxs_chunks_ends_the_build_out_of_memory() {
    let (query, segments) = x_growth_query();
    // BLASTX's bucket fill in one part (word size 5): its arena doubles from one unit, a slab of as
    // many units as it has, to the room of every bucket's chunks; the limit is the last slab (the
    // block table, 68 bytes a slot of 4 KiB, is smaller still).
    let want = flat_table(x_try_build_flat_in_chunks(
        5,
        1100,
        &query,
        &segments,
        X_COUNT_CHUNK,
        0,
    ));
    let backbone = want.starts.len() - 1;
    let chunks: usize = (0..backbone.div_ceil(1 << X_BUCKET_SHIFT))
        .map(|bucket| {
            let first = bucket << X_BUCKET_SHIFT;
            let end = ((bucket + 1) << X_BUCKET_SHIFT).min(backbone);
            ((want.starts[end] - want.starts[first]) as usize).div_ceil(X_BX_CHUNK as usize)
        })
        .sum();
    let units = chunks.div_ceil(1 << X_BX_SLOT_SHIFT).next_power_of_two();
    let arena = ((units / 2) << X_BX_SLOT_SHIFT) * X_BX_CHUNK_BYTES + X_BX_CHUNK_BYTES;
    for (vector, size) in [
        ("starts", std::mem::size_of_val(want.starts.as_slice())),
        ("hits", want.hits.len() * std::mem::size_of::<u16>()),
        ("PV", std::mem::size_of_val(want.pv.as_slice())),
    ] {
        assert!(
            size < arena,
            "BLASTX: {vector} {size} bytes, the arena {arena}"
        );
    }
    x_refused_at(
        "BLASTX's chunks",
        arena,
        &want,
        &|| match x_bx_buckets_with::<_, u16, [u8], X_COUNT_CHUNK>(
            Blosum62Compressed,
            5,
            1100,
            &query,
            &segments,
            false,
            1,
            None,
            |letters| letters,
        ) {
            XBucketBuild::Built(built) => built.map(x_wide_offsets),
            XBucketBuild::Declined => panic!("BLASTX's fill declines this query"),
        },
    );
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_refused_growth_of_a_later_waves_hits_ends_the_build_out_of_memory() {
    let (query, segments) = x_growth_query();
    // The record fill at word size 6 (waves) in blocks of 64 entries, its starts from a spare:
    // the hits take wave 0's room, then each later wave's (`reserve_exact`); the limit is the
    // last wave's growth, to every hit.
    let want = flat_table(x_try_build_flat_in_chunks(
        6,
        2100,
        &query,
        &segments,
        X_COUNT_CHUNK,
        0,
    ));
    let header = XHeader::new(6).expect("word size 6");
    let wave0 = x_bucket_wave(0, x_wave_letters(&header, X_WAVE_CELLS), &header);
    let wave0_hits = want.starts[wave0.cells.end] as usize;
    let hits = std::mem::size_of_val(want.hits.as_slice());
    assert!(wave0_hits < want.hits.len(), "hits past wave 0");
    assert!(
        std::mem::size_of_val(want.pv.as_slice()) < hits,
        "PV {} bytes, the hits {hits}",
        std::mem::size_of_val(want.pv.as_slice())
    );
    x_refused_at("the record fill's later waves", hits, &want, &|| {
        let spare = XFlatSpare(Mutex::new((
            Vec::with_capacity(header.backbone_size + 1),
            Vec::new(),
            Vec::new(),
        )));
        let fill = XRecordFill {
            parts: 1,
            spare: Some(&spare),
            ..XRecordFill::default()
        };
        match x_buckets_with::<_, 64, X_COUNT_CHUNK>(
            Blosum62Compressed,
            6,
            2100,
            &query,
            &segments,
            fill,
            None,
        ) {
            XBucketBuild::Built(built) => built,
            XBucketBuild::Declined => panic!("the record fill declines this query"),
        }
    });
}

/// Refuses the flat builders' allocations made on this thread of at least `limit` bytes
/// (`X_TEST_REFUSED_BYTES`) and, where `unmapped`, builds as with an allocator other than 64-bit
/// glibc's (`X_TEST_UNMAPPED`), until it is dropped.
struct XRefusingHere;

impl XRefusingHere {
    fn new(limit: usize, unmapped: bool) -> Self {
        X_TEST_REFUSED_BYTES.set(limit);
        X_TEST_UNMAPPED.set(unmapped);
        Self
    }
}

impl Drop for XRefusingHere {
    fn drop(&mut self) {
        X_TEST_REFUSED_BYTES.set(usize::MAX);
        X_TEST_UNMAPPED.set(false);
    }
}

// Item X-wasmcell of line RG-X: a record that the allocator refused a block's room writes its
// sinks' later entries over its own room (`XRecord::void_room`), so that the neighbour loops test
// no refusal: no sink call, up to a group of `X_PAIR_GROUP` entries, panics or allocates (the
// capacity stays the first block's, `X_RECORD_FIRST_FLOOR` entries), and `len` still counts every
// append (`record_offset`'s count). Mutations caught: `more` leaving no room (`one`'s index panics,
// `many_coded` sets a length past the capacity), `void_room` allocating (the capacity grows),
// `void_room` not adding the dropped entries to `before` (`len` falls), `new` without the floor
// (the first block's room).
#[test]
fn a_refused_record_writes_over_its_own_room() {
    let _refusing = XRefusingHere::new(4 * X_RECORD_FIRST_FLOOR + 1, false);
    let group = [0u8; X_PAIR_GROUP];
    let mut record = XRecord::<64>::new(0);
    let room = record.last.capacity();
    assert_eq!(room, X_RECORD_FIRST_FLOOR, "the first block's room");
    let mut made = 0;
    while made < room {
        record.many_coded(0, 1, &group);
        made += X_PAIR_GROUP;
    }
    assert!(!record.refused);
    for i in 0..300u32 {
        match i % 3 {
            0 => {
                record.many_coded(i, 1, &group);
                made += X_PAIR_GROUP;
            }
            1 => {
                let codes = &group[..i as usize % X_PAIR_GROUP];
                record.many_coded(i, 1, codes);
                made += codes.len();
            }
            _ => {
                record.one(i);
                made += 1;
            }
        }
        assert!(record.refused, "the second block's room is refused");
        assert_eq!(record.last.capacity(), room, "no allocation");
        assert!(record.last.len() <= room);
        assert_eq!(record.len(), made);
    }
}

// Item X-wasmcell of line RG-X: a run whose record the allocator refused its first block makes no
// appends (`XRunAppendState::record_offset` checks before each offset's), so that `void_room`
// never meets a record without room; a refusal at the run's last offset stops the run at its
// `finish` (no `blocks_from` of a void record); both end `OutOfMemory` (`x_workers_stop`).
// Mutations caught: the check after the appends (the first offset's appends are made), `finish`
// not checking the refusal (the run is claimed: `blocks_from`'s debug assert, or `runs`).
#[test]
fn a_refused_record_stops_its_run() {
    use std::sync::atomic::{AtomicBool, AtomicUsize};
    let (appended, stopped) = (AtomicUsize::new(0), AtomicBool::new(false));
    let worker = |first: usize| {
        let (targets, per_offset) = x_worker_record::<64>(first, 16);
        XWorkerRecord {
            targets,
            per_offset,
            runs: Vec::new(),
            stop: false,
        }
    };
    // Refused when made: the first offset makes no appends.
    let mut made_refused = {
        let _refusing = XRefusingHere::new(4, false);
        worker(1000)
    };
    assert!(made_refused.targets.refused);
    let mut state = XRunAppendState::<64, X_COUNT_CHUNK>::new(
        &mut made_refused,
        0,
        usize::MAX,
        1,
        &appended,
        &stopped,
        None,
    );
    let mut emitted = false;
    assert!(!state.record_offset(0, |_| emitted = true));
    assert!(!emitted, "a record refused when made is written");
    state.finish(0, 4);
    assert!(made_refused.stop && made_refused.runs.is_empty());
    assert_eq!(made_refused.targets.len(), 0);
    // Refused at the run's last offset: the offset's appends are counted, the run stops at `finish`.
    let mut refused_late = worker(0);
    assert!(!refused_late.targets.refused);
    {
        let _refusing = XRefusingHere::new(4 * X_RECORD_FIRST_FLOOR + 1, false);
        let mut state = XRunAppendState::<64, X_COUNT_CHUNK>::new(
            &mut refused_late,
            0,
            usize::MAX,
            1,
            &appended,
            &stopped,
            None,
        );
        assert!(state.record_offset(0, |targets| {
            for _ in 0..3 {
                targets.many_coded(0, 1, &[0u8; X_PAIR_GROUP]);
            }
        }));
        state.finish(0, 4);
    }
    assert!(refused_late.targets.refused);
    assert!(refused_late.stop && refused_late.runs.is_empty());
    assert_eq!(refused_late.targets.len(), 3 * X_PAIR_GROUP);
    assert!(matches!(
        x_workers_stop(&[made_refused, refused_late]),
        XFlatStop::OutOfMemory
    ));
}

// Item X-wasmcell of line RG-X: BLASTX's chunks that the allocator refused a slab write their later
// appends over the last entry of the arena's first chunk (`XBxChunkStore::void_entry`), so that the
// neighbour loops test no refusal: no append panics or allocates, an append that needs a new unit
// leaves its bucket's count as it was (a piece's counts, `count`, never fall), and `total` counts
// every append; on the
// slabs that grow from one unit (`X_TEST_UNMAPPED`) and on those glibc maps. A part refused its
// first slab holds none. Mutations caught: `void_entry` at a chunk's first entry (the counts fall),
// `cut` allocating once refused (the arena grows).
#[test]
fn refused_chunks_write_over_their_first_chunk() {
    let buckets = 4;
    let layout = {
        let _unmapped = XRefusingHere::new(X_BX_CHUNK_BYTES << X_BX_SLOT_SHIFT, true);
        let layout = XBxLayout::new(buckets);
        let chunks = XBucketChunks::new(buckets, layout);
        assert!(chunks.store.refused && chunks.store.arena.slabs.is_empty());
        assert_eq!(chunks.count(0), 0);
        layout
    };
    assert_eq!((layout.per_group, layout.groups, layout.page), (4, 1, 0));
    // Two slabs of a unit each, then one of two units refused.
    let unit = X_BX_CHUNK_BYTES << X_BX_SLOT_SHIFT;
    let _refusing = XRefusingHere::new(unit + X_BX_CHUNK_BYTES + 1, true);
    let chunks = XBucketChunks::new(buckets, layout);
    assert_eq!(chunks.store.arena.room, 1, "a unit's room");
    x_refused_after(chunks, 2);
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    {
        // A kept arena whose one slab earlier builds covered, its holes taken by other groups.
        let _refusing = XRefusingHere::new(usize::MAX, false);
        let layout = XBxLayout::new(buckets);
        assert!(layout.returns_pages());
        let arena = XBxArena::new(layout).expect("an arena");
        let mut chunks = XBucketChunks::on(Ok(arena), buckets, layout);
        let room = chunks.store.arena.room;
        chunks.store.arena.units.resize(room, X_BX_HOLE);
        X_TEST_REFUSED_BYTES.set(X_MAPPED_BYTES);
        x_refused_after(chunks, 1);
    }
}

// Line RG-X item M8-FIX-W6HSAP: where no page can be returned (a WebAssembly memory keeps every page
// it grows by), a part's slabs hold at most a slot, or twice its chunks' slots, and the alignment of
// each slab, however few appends it has. Mutations caught: a unit of several slots there, a slab of
// 32 MiB.
#[test]
fn a_part_without_page_returns_holds_at_most_twice_its_chunks() {
    let _unmapped = XRefusingHere::new(usize::MAX, true);
    let buckets = 200;
    let slot = X_BX_CHUNK_BYTES << X_BX_SLOT_SHIFT;
    for chunks_each in [1u32, 2, 7, 40] {
        for used in [1, 16, 17, 100, buckets] {
            let mut chunks = XBucketChunks::new(buckets, XBxLayout::new(buckets));
            for b in 0..used as u32 {
                for i in 0..(chunks_each - 1) * X_BX_CHUNK + 1 {
                    chunks.one((b << X_BUCKET_SHIFT) | (i % 7));
                }
            }
            let slabs = &chunks.store.arena.slabs;
            let held: usize = slabs.iter().map(|slab| slab.room.capacity() * 4).sum();
            let slots = (used * chunks_each as usize).div_ceil(1 << X_BX_SLOT_SHIFT);
            let most = slots.next_power_of_two() * slot + slabs.len() * X_BX_CHUNK_BYTES;
            assert!(
                held <= most,
                "{used} buckets of {chunks_each}: {held} > {most}"
            );
        }
    }
}

/// Bucket 0 fills `units` units of `chunks`; the first append after them meets the refusal, which
/// the later ones keep.
fn x_refused_after(mut chunks: XBucketChunks, units: u32) {
    let buckets = chunks.next.len() as u32;
    let cell = |b: u32, i: u32| (b << X_BUCKET_SHIFT) | (i % 7);
    let filled = units * chunks.store.layout.unit_chunks() * X_BX_CHUNK;
    for i in 0..filled {
        chunks.one(cell(0, i));
    }
    assert!(!chunks.store.refused);
    let counts = |chunks: &XBucketChunks| -> Vec<u32> {
        (0..buckets as usize).map(|b| chunks.count(b)).collect()
    };
    assert_eq!(counts(&chunks), [filled, 0, 0, 0]);
    let slabs = chunks.store.arena.slabs.len();
    for i in 0..500u32 {
        chunks.one(cell(if i == 0 { 0 } else { i % buckets }, i));
        assert!(chunks.store.refused, "the next slab is refused");
        // The allocator would serve it again: a refused part asks no more.
        X_TEST_REFUSED_BYTES.set(usize::MAX);
        assert_eq!(chunks.store.arena.slabs.len(), slabs, "no allocation");
        assert_eq!(counts(&chunks), [filled, 0, 0, 0]);
    }
    assert_eq!(chunks.total, filled as usize + 500);
}

// Line RG-X item M8-FIX-W6HSAP: BLASTX's bucket fill that returns the arenas the pool would not keep
// while it places their buckets (`XBxChunkStore::release_group`) makes the table of the fill
// that returns none (`X_TEST_UNMAPPED`: one group) in one part, in 1 to 16 parts on a pool of 4
// threads, twice each (the second build takes the arenas the pool kept of the first, if any; the
// chunks of every build here pass the pool's bound, so some arenas pay): a page returned before its
// entries are placed reads zeros and changes the table. No page is returned twice, none where no
// page can be returned.
// Mutations caught: the release at a range's end whatever the group's count (a group split over
// ranges loses entries), a count of the buckets of the whole range (a group released early).
#[cfg(all(
    feature = "parallel",
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
))]
#[test]
fn blastx_bucket_fill_returning_group_units_makes_the_same_table() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let query = random_subject(&mut rng, 30_000, 0);
    let segments = vec![(0, 14_999), (15_003, 29_999)];
    let build = |parts: usize, unmapped: bool| {
        pool.install(|| {
            X_TEST_UNMAPPED.set(unmapped);
            let built = x_bx_buckets_unpooled::<5>(1100, &query, &segments, parts);
            X_TEST_UNMAPPED.set(false);
            built
        })
    };
    let returned = || {
        pool.broadcast(|_| X_PAGES_RETURNED.with(|log| std::mem::take(&mut *log.borrow_mut())))
            .concat()
    };
    let XBucketBuild::Built(Some(XFlatBuild::Table(want))) = build(1, true) else {
        panic!("the one-group fill builds this table");
    };
    assert!(returned().is_empty(), "one group: no page returned");
    for parts in [1, 2, 4, 7, 16] {
        for unmapped in [false, true] {
            for round in 0..2 {
                let what = format!("{parts} parts, unmapped {unmapped}, round {round}");
                let XBucketBuild::Built(Some(XFlatBuild::Table(got))) = build(parts, unmapped)
                else {
                    panic!("{what}: no table");
                };
                assert_eq!(got.starts, want.starts, "{what}: starts");
                assert_eq!(got.hits, want.hits, "{what}: hits");
                assert_eq!(got.pv, want.pv, "{what}: pv");
                assert_eq!(got.longest_chain, want.longest_chain, "{what}");
                assert_eq!(got.pv_array_bts, want.pv_array_bts, "{what}");
                let mut log = returned();
                if unmapped {
                    assert!(log.is_empty(), "{what}: no page returned");
                } else {
                    assert!(!log.is_empty(), "{what}: pages returned");
                }
                log.sort_unstable();
                assert!(
                    log.windows(2).all(|w| w[0].1 <= w[1].0),
                    "{what}: a page went back twice"
                );
            }
        }
    }
}

// Line RG-X item M8-FIX-W6HSAP, design review must-fix 1(a): the fill's units pay for the hits'
// pages only where the hits are made anew (`x_bx_pay`). A pooled build whose lent hits have the
// room returns no page (their pages were resident before it: a returned one would lower no peak),
// also where the pool keeps no arena (`X_TEST_BX_IDLE` 0), while the build that made them returns
// some there, and none where the pool keeps every arena. Mutations caught: `x_bx_pay` called
// whatever the room of the lent hits, an arena the pool keeps returned. The pool keeps hits
// of up to 32 MiB of capacity (`x_take_arena_sized`; larger ones go back to the system), so the
// query is short enough (1,200 letters: about 5 M appends, 12 MiB of hits with the slack) for the
// second build to take them.
// Other tests may lend or give back the pool's hits meanwhile: an attempt checks only where the
// first build made its hits (their capacity) and the second took them (their address).
#[cfg(all(
    feature = "parallel",
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
))]
#[test]
fn a_pooled_blastx_bucket_fill_on_lent_hits_with_room_returns_no_page() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .expect("test pool");
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let query = random_subject(&mut rng, 1_200, 0);
    let segments = vec![(0, 599), (603, 1_199)];
    let build = |idle: usize| {
        pool.install(|| {
            X_TEST_BX_IDLE.set(Some(idle));
            let built = x_bx_buckets_on::<5>(1100, &query, &segments, 2);
            X_TEST_BX_IDLE.set(None);
            match built {
                XBucketBuild::Built(Some(XFlatBuild::Table(table))) => table,
                _ => panic!("BLASTX's bucket fill builds this table"),
            }
        })
    };
    let returned = || {
        pool.broadcast(|_| X_PAGES_RETURNED.with(|log| std::mem::take(&mut *log.borrow_mut())))
            .concat()
    };
    let mut seen = Vec::new();
    for _ in 0..8 {
        x_flat_pool::<u16>().kept.clear();
        let _ = returned();
        drop(build(usize::MAX));
        assert!(returned().is_empty(), "kept arenas: no page returned");
        x_flat_pool::<u16>().kept.clear();
        let mut first = build(0);
        let made = first.hits.len() + first.hits.len() / 4;
        let first_log = returned();
        assert!(
            first.hits.capacity() * std::mem::size_of::<u16>() <= 32 << 20,
            "hits of {} entries: past the pool's bound",
            first.hits.capacity()
        );
        seen.push((first.hits.len(), first.hits.capacity()));
        if first.hits.capacity() != made {
            continue;
        }
        assert!(!first_log.is_empty(), "hits made anew: pages returned");
        let hits = first.hits.as_ptr();
        let want = first.hits.clone();
        x_give_back_flat(&mut first);
        let mut second = build(0);
        let second_log = returned();
        if second.hits.as_ptr() != hits {
            continue;
        }
        assert_eq!(second.hits, want, "the same table");
        assert!(
            second_log.is_empty(),
            "lent hits with room ({} of {}): no page returned",
            second.hits.len(),
            second.hits.capacity()
        );
        x_give_back_flat(&mut second);
        return;
    }
    panic!("no attempt made the hits and then lent them (hits, capacity): {seen:?}");
}

/// Whether the process holds the pages of unit `unit`: all of them or none.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn x_unit_held(arena: &XBxArena, unit: usize, layout: XBxLayout) -> bool {
    crate::utils::x_mapped::x_page_held(arena.at(arena.place(unit, layout)))
}

/// The units of `arena` whose pages the process holds, which are those it counts as holding some.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn x_units_held(arena: &XBxArena, layout: XBxLayout, what: &str) -> Vec<usize> {
    let held: Vec<usize> = (0..arena.room)
        .filter(|&unit| x_unit_held(arena, unit, layout))
        .collect();
    let counted: Vec<usize> = (0..arena.units.len())
        .filter(|&unit| arena.units[unit] != X_BX_HOLE)
        .collect();
    assert_eq!(held, counted, "{what}: the units with pages");
    held
}

/// `n` appends more to bucket `b`, each entry a function of its rank in the bucket (`x_bx_entry`).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn x_bx_append(chunks: &mut XBucketChunks, b: usize, n: u32) {
    let from = chunks.count(b);
    for i in from..from + n {
        let entry = x_bx_entry(b, i);
        chunks.high = entry & 0xffff_0000;
        chunks.one(((b as u32) << X_BUCKET_SHIFT) | (entry & 0xffff));
    }
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn x_bx_entry(b: usize, i: u32) -> u32 {
    ((i % 65_535 + 1) << 16) | ((i * 7 + b as u32) & ((1 << X_BUCKET_SHIFT) - 1))
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn x_bx_assert_bucket(chunks: &XBucketChunks, b: usize, n: u32, what: &str) {
    let mut i = 0;
    chunks.for_each(b, |entry| {
        assert_eq!(entry, x_bx_entry(b, i), "{what}: bucket {b}, entry {i}");
        i += 1;
    });
    assert_eq!(i, n, "{what}: bucket {b}");
}

// Line RG-X item M8-FIX-W6HSAP: an arena that pays (`XBxChunkStore::return_as_placed`) returns each
// block of 1 MiB that holds pages exactly once: at once where this build cut none of its units, else
// as soon as every group with units in it is placed (`release_group`), whole, its units of an
// earlier build and its groups' partly filled ones included; adjacent blocks in one range. The
// groups not placed read as they were appended. With the groups placed one after the other the
// blocks returned after each are checked; on 4 threads at once, that the blocks went back once
// each and no page is held. A group without a chunk (14) returns nothing. Mutations caught: a
// block returned at its first group (entries read as zeros), a stale unit that holds a block, a
// partial unit kept, a block counted by groups that place it twice.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_paying_arena_returns_each_block_once_its_last_group_is_placed() {
    let buckets = 32;
    let layout = XBxLayout::new(buckets);
    assert_eq!((layout.per_group, layout.groups), (2, 16));
    let goal = |b: usize, round: usize| match b {
        28 | 29 => 0,
        30 | 31 => 100,
        b if round == 0 => (b as u32 % 5 + 1) * 90_000 + 7 * b as u32,
        b => (b as u32 % 3 + 1) * 40_000 + 11 * b as u32,
    };
    let build = |arena: XBxArena, round: usize| {
        let mut chunks = XBucketChunks::on(Ok(arena), buckets, layout);
        for _ in 0..500 {
            for b in 0..buckets {
                let left = goal(b, round) - chunks.count(b);
                x_bx_append(&mut chunks, b, left.min(1_000));
            }
        }
        chunks
    };
    let returned = || X_PAGES_RETURNED.with(|log| std::mem::take(&mut *log.borrow_mut()));
    for threads in [1, 4] {
        // The second build leaves pages of the first uncut.
        let mut first = build(XBxArena::new(layout).expect("an arena"), 0);
        let mut chunks = build(first.store.end_build(), 1);
        let store = &mut chunks.store;
        x_units_held(&store.arena, layout, "before any return");
        // Per block with pages: its address and the groups with units in it.
        let blocks: Vec<(usize, Vec<usize>)> = store
            .arena
            .units
            .chunks(layout.block_units())
            .enumerate()
            .filter(|(_, units)| units.iter().any(|&unit| unit != X_BX_HOLE))
            .map(|(block, units)| {
                let groups = (0..layout.groups)
                    .filter(|&g| units.contains(&(X_BX_CUT + g as u8)))
                    .collect();
                let first = store.arena.place(block * layout.block_units(), layout);
                (store.arena.at(first), groups)
            })
            .collect();
        assert!(blocks.iter().any(|(_, groups)| groups.is_empty()));
        assert!(blocks.iter().any(|(_, groups)| groups.len() == 1));
        assert!(blocks.iter().any(|(_, groups)| groups.len() > 1));
        assert!(blocks.iter().all(|(_, groups)| !groups.contains(&14)));
        // The ranges of the blocks whose groups are `placed`, but for those `gone` before.
        let mut gone = vec![false; blocks.len()];
        let mut due = |placed: &[usize]| {
            let mut ranges: Vec<(usize, usize)> = Vec::new();
            for ((at, groups), gone) in blocks.iter().zip(&mut gone) {
                if !*gone && groups.iter().all(|g| placed.contains(g)) {
                    *gone = true;
                    match ranges.last_mut() {
                        Some(range) if range.1 == *at => range.1 += X_BX_BLOCK,
                        _ => ranges.push((*at, at + X_BX_BLOCK)),
                    }
                }
            }
            ranges
        };
        let _ = returned();
        store.return_as_placed();
        assert_eq!(returned(), due(&[]), "the blocks of the first build");
        let order = [5, 0, 15, 1, 9, 2, 14, 3, 13, 4, 12, 6, 11, 7, 10, 8];
        if threads == 1 {
            for placed in 1..=order.len() {
                chunks.store.release_group(order[placed - 1]);
                assert_eq!(returned(), due(&order[..placed]), "{placed} groups placed");
                for b in (0..buckets).filter(|b| !order[..placed].contains(&(b / 2))) {
                    x_bx_assert_bucket(&chunks, b, goal(b, 1), "after a return");
                }
            }
        } else {
            let store = &chunks.store;
            let mut log: Vec<(usize, usize)> = std::thread::scope(|scope| {
                let tasks: Vec<_> = (0..threads)
                    .map(|task| {
                        scope.spawn(move || {
                            for &g in order.iter().skip(task).step_by(threads) {
                                store.release_group(g);
                            }
                            X_PAGES_RETURNED.with(|log| std::mem::take(&mut *log.borrow_mut()))
                        })
                    })
                    .collect();
                tasks
                    .into_iter()
                    .flat_map(|task| task.join().expect("a task"))
                    .collect()
            });
            log.sort_unstable();
            let bytes = |ranges: &[(usize, usize)]| -> usize {
                ranges.iter().map(|(from, to)| to - from).sum()
            };
            assert!(log.windows(2).all(|w| w[0].1 <= w[1].0), "a block twice");
            assert_eq!(bytes(&log), bytes(&due(&order)), "every block");
        }
        let arena = &chunks.store.arena;
        for unit in 0..arena.room {
            assert!(!x_unit_held(arena, unit, layout), "unit {unit}");
        }
    }
    // An arena of one partial page.
    let mut chunks = XBucketChunks::on(XBxArena::new(layout), buckets, layout);
    x_bx_append(&mut chunks, 7, 1);
    chunks.store.return_as_placed();
    assert!(returned().is_empty());
    let home = chunks.store.arena.at(0);
    (0..layout.groups).for_each(|g| chunks.store.release_group(g));
    assert_eq!(returned(), [(home, home + X_BX_BLOCK)]);
}

// Line RG-X item M8-FIX-W6HSAP: in an arena that holds pages in homes only, each group's first unit
// is its home, whichever group opens a chunk first, so that two builds on one arena whose groups
// open in opposite orders leave resident only the units either wrote, group 5's too, which only the
// first wrote, and the arena counts them (`x_units_held`): a new arena holds none. The
// pool counts it as the most bytes of chunks a build opened, whatever the pages. Mutations caught:
// a group's first unit cut in the order the groups open, a unit the second build did not write
// counted a hole, `used` the last build's.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn groups_open_chunks_in_their_homes_whatever_their_order() {
    let buckets = 32;
    let layout = XBxLayout::new(buckets);
    assert!(layout.returns_pages());
    let mut arena = XBxArena::new(layout).expect("an arena");
    assert!(x_units_held(&arena, layout, "a new arena").is_empty());
    let mut used = 0;
    // Groups 1 to 15 in the first build, 15 down to 0 but for 5 in the second.
    for round in 0..2 {
        let mut chunks = XBucketChunks::on(Ok(arena), buckets, layout);
        for rank in 0..buckets - 2 * (1 - round) {
            let b = if round == 0 {
                rank + 2
            } else {
                buckets - 1 - rank
            };
            if round == 1 && b / layout.per_group == 5 {
                continue;
            }
            let n = if round == 0 { 450 } else { 40 + b as u32 };
            x_bx_append(&mut chunks, b, n);
            x_bx_assert_bucket(&chunks, b, n, "a build");
        }
        for (g, &unit) in chunks.store.arena.units.iter().enumerate() {
            let want = match (round, g) {
                (0, 0) => X_BX_HOLE,
                (1, 5) => X_BX_RESIDENT,
                _ => X_BX_CUT + g as u8,
            };
            assert_eq!(unit, want, "round {round}, unit {g}");
        }
        used = used.max(
            (0..buckets)
                .map(|b| chunks.count(b).div_ceil(X_BX_CHUNK))
                .sum(),
        );
        arena = chunks.store.end_build();
        assert_eq!(arena.used, used as usize * X_BX_CHUNK_BYTES);
        let want: Vec<usize> = (1 - round..layout.homes()).collect();
        assert_eq!(x_units_held(&arena, layout, "a build's end"), want);
    }
}

// Line RG-X item M8-FIX-W6HSAP: `x_bx_pay` makes the arenas pay that the pool would free, each part's
// own, and frees the idle ones that the parts' gives would; a payer is not given back, whatever the
// bound then. With the last part's bytes as the bound: the first part's arena is freed by the last
// one's give, the third's passes the bound alone, the second part took no piece. Other tests' builds
// may take or free the pool's arenas meanwhile: one attempt of several finds it as it should be.
// Mutations caught: the pool's answers put on other parts, a payer given back, an idle arena that
// the gives free left in the pool.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn the_arenas_the_pool_would_free_pay_and_are_not_given_back() {
    let buckets = 32;
    let layout = XBxLayout::new(buckets);
    // A part of `n` chunks, with what the pool would know its arena by.
    let part = |task: usize, n: u32| {
        let mut appends = XBucketChunks::on(XBxArena::new(layout), buckets, layout);
        for i in 0..n {
            x_bx_append(&mut appends, i as usize % buckets, X_BX_CHUNK);
        }
        let known = (appends.store.arena.slabs[0].at, appends.store.used());
        assert_eq!(known.1, n as usize * X_BX_CHUNK_BYTES);
        let worker = XBxWorker {
            task,
            appends,
            piece_counts: Vec::new(),
        };
        (Some(worker), known)
    };
    let in_pool = |(at, used): (usize, usize)| {
        let arena = x_lock(&X_BX_ARENAS).take::<true>(used, |arena, touched| {
            touched == used && arena.slabs[0].at == at
        });
        arena.is_some()
    };
    let attempt = || {
        let (idle, idle_known) = part(0, 41);
        let (first, first_known) = part(0, 37);
        let (third, third_known) = part(2, 90);
        let (last, last_known) = part(3, 53);
        let mut workers = vec![first, None, third, last];
        X_TEST_BX_IDLE.set(Some(usize::MAX));
        drop(idle);
        X_TEST_BX_IDLE.set(Some(last_known.1));
        x_bx_pay(&mut workers);
        let idle_left = in_pool(idle_known);
        let pay: Vec<Option<bool>> = workers
            .iter()
            .map(|worker| Some(worker.as_ref()?.appends.store.returns.is_some()))
            .collect();
        assert_eq!(pay, [Some(true), None, Some(true), Some(false)]);
        // The pool would now keep every arena it is given.
        X_TEST_BX_IDLE.set(Some(usize::MAX));
        drop(workers);
        X_TEST_BX_IDLE.set(None);
        [
            idle_left,
            in_pool(first_known),
            in_pool(third_known),
            in_pool(last_known),
        ]
    };
    let seen: Vec<[bool; 4]> = (0..8).map(|_| attempt()).collect();
    assert!(
        seen.contains(&[false, false, false, true]),
        "in the pool (idle, first, third, last part's): {seen:?}"
    );
}

// Line RG-X item M8-FIX-W6HSAP: the order in which the groups of a kept arena cut its units
// (`XBxChunkStore::next_unit`), with units of 4 KiB: the home that holds pages, a run of resident
// units in address order that ends at a hole or at a block's end (256 units), another group's
// resident unit, the home that holds none, then a run of holes that ends at a resident unit, a
// block's end or the covered units' end, then a run of new units up to a block's end. Mutations
// caught: a run past a block's end, the lowest resident unit taken from a run while unreserved ones
// are left, a new unit cut before a hole, a unit cut twice.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_kept_arenas_units_are_cut_resident_first_in_runs_of_a_block() {
    let layout = XBxLayout {
        per_group: 2,
        groups: 16,
        page: 4096,
        unit: 4096,
    };
    let mut arena = XBxArena::new(layout).expect("an arena");
    arena.units.resize(600, X_BX_HOLE);
    for unit in [3, 20, 21, 22, 254, 255, 256, 257, 300] {
        arena.units[unit] = X_BX_RESIDENT;
    }
    let mut chunks = XBucketChunks::on(Ok(arena), 32, layout);
    let store = &mut chunks.store;
    let mut cut = |g: usize, want: &[usize]| {
        for &want in want {
            let chunk = store.cut(g).expect("a unit");
            let at = store.arena.at(store.arena.place(want, layout));
            assert_eq!(store.at(chunk), at, "group {g}, unit {want}");
        }
    };
    cut(3, &[3, 20]);
    cut(0, &[254]);
    cut(1, &[256]);
    cut(2, &[300]);
    cut(3, &[21, 22, 255]);
    cut(0, &[257, 0]);
    cut(1, &[1, 16, 17]);
    cut(4, &[4, 23]);
    cut(1, &[18, 19, 258]);
    cut(5, &[5, 301]);
    cut(6, &[6, 512]);
    cut(7, &[7, 600]);
    cut(8, &[8, 768]);
    cut(7, &[601]);
    assert_eq!(store.arena.units.len(), 1024);
    // The next build starts from what this one cut, the rest of the runs holes again.
    let arena = store.end_build();
    let resident = arena.units.iter().filter(|&&unit| unit == X_BX_RESIDENT);
    assert_eq!(resident.count(), 27);
    assert_eq!(arena.units[24], X_BX_HOLE);
}

// Line RG-X item M8-FIX-W6HSAP: an arena grows by a slab that glibc maps, off transparent huge
// pages (its mapping carries `nh`, where the kernel has them) with no page resident, and no unit
// moves: the entries of both slabs read as appended. Blocks go back in one range a slab. Mutations
// caught: a slab without the advice, a unit's address taken from another slab, a range across two
// slabs.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn an_arena_grows_by_a_slab_and_moves_no_unit() {
    let layout = XBxLayout::new(32);
    let mut chunks = XBucketChunks::on(XBxArena::new(layout), 32, layout);
    let slab = X_BX_SLAB_BLOCKS * layout.block_units();
    assert_eq!(chunks.store.arena.room, slab);
    let first = chunks.store.arena.slabs[0].at;
    // Group 0: its home, the slab's other units past the homes, two units and a part of a third.
    let n = (1 + slab - X_BX_GROUPS + 2) as u32 * layout.unit_chunks() * X_BX_CHUNK + 100;
    x_bx_append(&mut chunks, 0, n);
    x_bx_assert_bucket(&chunks, 0, n, "two slabs");
    let arena = &chunks.store.arena;
    assert_eq!((arena.slabs.len(), arena.room), (2, 2 * slab));
    assert_eq!(arena.slabs[0].at, first);
    assert!(x_unit_held(arena, slab + 2, layout) && !x_unit_held(arena, slab + 3, layout));
    let starts = [first, arena.slabs[1].at];
    if std::path::Path::new("/sys/kernel/mm/transparent_hugepage").exists() {
        for at in starts {
            let flags = crate::utils::x_mapped::x_vm_flags_at(at);
            assert!(flags.iter().any(|flag| flag == "nh"), "the slab at {at:#x}");
        }
    }
    chunks.store.return_as_placed();
    X_PAGES_RETURNED.with(|log| log.borrow_mut().clear());
    chunks.store.release_group(0);
    assert_eq!(
        X_PAGES_RETURNED.with(|log| log.borrow().clone()),
        [
            (starts[0], starts[0] + X_BX_SLAB_BLOCKS * X_BX_BLOCK),
            (starts[1], starts[1] + X_BX_BLOCK)
        ]
    );
}

// Line RG-X item M8-FIX-W6HSAP, design review should-fix 5: the part's block table grows to a
// mapped capacity once it reaches `X_MAPPED_FROM` bytes (`XBxChunkStore::cut`, `x_mapped_growth`),
// so that a large build's table does not double in the heap of the part's thread and stay there
// freed. Below that it is a heap one. Mutation caught: the table grown by doubling only (its
// capacity never mapped).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_bucket_fill_maps_its_block_table_once_it_reaches_the_mapped_size() {
    use crate::utils::x_mapped::{x_is_mapped, X_MAPPED_BYTES, X_MAPPED_FROM};
    let size = std::mem::size_of::<XBxSlot>();
    let layout = XBxLayout::new(32);
    let mut chunks = XBucketChunks::new(32, layout);
    let store = &mut chunks.store;
    let _ = store.cut(0).expect("a unit");
    let first = store.slots.capacity() * size;
    assert!(
        !x_is_mapped(first),
        "the first table in the heap ({first} bytes)"
    );
    while store.slots.len() * size < X_MAPPED_FROM {
        let _ = store.cut(0).expect("a unit");
    }
    let last = store.slots.capacity() * size;
    assert!(
        x_is_mapped(last) && last >= X_MAPPED_BYTES,
        "the table past the mapped size: {last} bytes"
    );
    // No chunk is opened in the units, so the pool would count this arena's pages as 0 bytes: it is not
    // for the pool.
    store.arena = XBxArena::default();
}

// Line RG-X item M8-FIX-W6HSAP (its A/B of 2026-12-24): the advice covers a block's whole mapping,
// so that the block stays in one mapping and a growth of it is glibc's `mremap` (which takes no
// range across two mappings), its written pages not faulted again. Advice on the pages whole
// inside the block split the mapping at glibc's header page, and glibc's `realloc` then copied the
// block at each growth (minflt x1.8 and wall +10-15 % on the A/B's large BLASTX builds). Where
// glibc serves the block from a heap's free room, the advice makes its pages one mapping too.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_block_kept_off_huge_pages_stays_one_mapping() {
    use crate::utils::x_mapped::{x_is_mapped, x_mapping_at, X_MAPPED_BYTES};
    let n = X_MAPPED_BYTES / std::mem::size_of::<u32>();
    let block = x_try_with_capacity::<u32>(n).expect("a block");
    let bytes = block.capacity() * std::mem::size_of::<u32>();
    assert!(x_is_mapped(bytes));
    x_no_huge_pages(&block);
    let base = block.as_ptr() as usize;
    let mapping = x_mapping_at(base);
    assert!(
        mapping.start <= base && base + bytes <= mapping.end,
        "the block {base:#x}+{bytes:#x} split: {mapping:x?} holds its first byte"
    );
}

// Item BX-W2 of line RG-X: each bucket's entries are its appends in order (`for_each`, `take` in
// pieces, `count`, `counts_into`) and `total` counts them, whichever of a call's appends opens a
// chunk and wherever the arena grows: from one unit on the heap (`X_TEST_UNMAPPED`), by slabs that
// move no unit. Mutations caught: an entry written at its bucket's address before the next (`next`
// keeping `at`), the cell not masked to its index in its bucket, `high` read when a chunk opens
// only, `total` adding one per call, `take` or `for_each` reading another bucket's chunk.
#[test]
fn appends_land_in_their_buckets_in_order_as_the_arena_grows() {
    let _unmapped = XRefusingHere::new(usize::MAX, true);
    let buckets = 300usize;
    let mask = (1u32 << X_BUCKET_SHIFT) - 1;
    let mut chunks = XBucketChunks::new(buckets, XBxLayout::new(buckets));
    assert_eq!(chunks.store.arena.room, 1, "a unit on the heap");
    let addresses = |chunks: &XBucketChunks| -> Vec<usize> {
        chunks
            .store
            .arena
            .slabs
            .iter()
            .map(|slab| slab.at)
            .collect()
    };
    let mut want: Vec<Vec<u32>> = vec![Vec::new(); buckets];
    let mut seed = 0x9E37_79B9u32;
    let mut rand = move || {
        seed ^= seed << 13;
        seed ^= seed >> 17;
        seed ^= seed << 5;
        seed
    };
    let put = |want: &mut Vec<Vec<u32>>, high: u32, cell: u32| {
        want[(cell >> X_BUCKET_SHIFT) as usize].push(high | (cell & mask));
    };
    for offset in 0..8000u32 {
        let high = offset << 16;
        chunks.high = high;
        let slabs = addresses(&chunks);
        let partial = rand() % ((buckets as u32 - 1) << X_BUCKET_SHIFT);
        match rand() % 3 {
            0 => {
                let cell = rand() % ((buckets as u32) << X_BUCKET_SHIFT);
                chunks.one(cell);
                put(&mut want, high, cell);
            }
            1 => {
                // Codes of a byte, over a bucket's range of cells.
                let codes: Vec<u8> = (0..rand() % 40).map(|_| (rand() % 256) as u8).collect();
                chunks.many_coded(partial, 4, &codes);
                for &code in &codes {
                    put(&mut want, high, partial + u32::from(code) * 4);
                }
            }
            _ => {
                let scale = 1 + rand() % 40;
                let codes: Vec<u8> = (0..rand() % 40).map(|_| (rand() % 24) as u8).collect();
                chunks.many_coded(partial, scale, &codes);
                for &code in &codes {
                    put(&mut want, high, partial + u32::from(code) * scale);
                }
            }
        }
        assert!(addresses(&chunks).starts_with(&slabs), "no unit moves");
    }
    assert!(!chunks.store.refused);
    assert!(chunks.store.arena.slabs.len() > 2, "the arena grew");
    assert_eq!(chunks.total, want.iter().map(Vec::len).sum::<usize>());
    let mut counts = Vec::new();
    chunks.counts_into(&mut counts);
    for (b, want) in want.iter().enumerate() {
        assert!(
            want.len() > 2 * X_BX_CHUNK as usize,
            "bucket {b}: a few chunks"
        );
        assert_eq!(chunks.count(b) as usize, want.len(), "bucket {b}");
        assert_eq!(counts[b] as usize, want.len(), "bucket {b}");
        let mut got = Vec::new();
        chunks.for_each(b, |entry| got.push(entry));
        assert_eq!(&got, want, "bucket {b}: for_each");
        got.clear();
        let mut cursor = (u32::MAX, 0);
        let mut left = want.len() as u32;
        while left != 0 {
            let n = (1 + rand() % 100).min(left);
            chunks.take(b, &mut cursor, n, |entry| got.push(entry));
            left -= n;
        }
        assert_eq!(&got, want, "bucket {b}: take");
    }
}
