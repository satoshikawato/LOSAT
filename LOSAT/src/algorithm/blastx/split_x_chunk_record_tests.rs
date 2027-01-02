use super::{
    prepare_queries, split_queries, x_chunk_masks, x_chunk_record, FastaRecord, DEFAULT_SIZES,
};
use crate::blastinput::fasta_reader::RecordSource;

/// A query of 30,000 letters of no repeat in its frames, with masks at the chunks' borders.
fn whole() -> FastaRecord {
    FastaRecord {
        internal_id: "Query_1".to_string(),
        title: b"long query".to_vec(),
        sequence: (0..30_000u32)
            .map(|k| b"ACGT"[(k.wrapping_mul(2_654_435_761) >> 30) as usize])
            .collect(),
        lowercase_masks: vec![(0, 9), (100, 299), (9_990, 10_010), (29_990, 29_999)],
        source: Some(Box::new(RecordSource {
            defline: b">long query".to_vec(),
            ..RecordSource::default()
        })),
        around: None,
        skipped: None,
    }
}

/// The reference of `x_chunk_record`: the chunk's record cut from a copy of the whole one.
fn x_chunk_record_from_copy(whole: &FastaRecord, start: usize, end: usize) -> FastaRecord {
    let mut record = whole.clone();
    record.sequence = record.sequence[start..end].to_vec();
    record.lowercase_masks = x_chunk_masks(whole, start, end);
    record.source = whole.source.as_deref().map(RecordSource::without_uncut);
    record
}

// The chunk's record equals the one from the copy in every field, at ranges that hold, cross
// and miss the masks.
#[test]
fn a_chunks_record_equals_the_one_cut_from_a_copy() {
    let whole = whole();
    for (start, end) in [
        (0, 10_002),
        (9_705, 19_707),
        (10, 100),
        (299, 300),
        (300, 9_000),
        (29_000, 30_000),
    ] {
        let new = x_chunk_record(&whole, start, end);
        let old = x_chunk_record_from_copy(&whole, start, end);
        assert_eq!(format!("{new:?}"), format!("{old:?}"), "{start}..{end}");
        assert_eq!(new.sequence.len(), end - start);
    }
}

// `split_queries` does split this query, and each chunk holds what a
// record cut from a copy prepares, masks included.
#[test]
fn a_split_querys_chunks_are_prepared_as_from_a_copy() {
    let whole = whole();
    let options = super::super::stage_c_tests::options();
    let records = std::slice::from_ref(&whole);
    let full = prepare_queries(records, &options).unwrap();
    let chunks = split_queries(records, &full, &options, DEFAULT_SIZES).unwrap();
    assert!(chunks.len() > 1, "{} chunks", chunks.len());
    for chunk in &chunks {
        let (start, end) = (chunk.range.start, chunk.range.end);
        let old = x_chunk_record_from_copy(&whole, start, end);
        let old = prepare_queries(&[old], &options).unwrap();
        let new = &chunk.prepared;
        assert_eq!(new.original_lengths, old.original_lengths, "{start}..{end}");
        assert_eq!(new.sequence_start, old.sequence_start, "{start}..{end}");
        assert_eq!(
            new.sequence_start_nomask, old.sequence_start_nomask,
            "{start}..{end}"
        );
        assert_eq!(new.lookup_segments, old.lookup_segments, "{start}..{end}");
    }
}

/// `whole` cut `offset` letters into its record, keeping the record's letters: `before` lower
/// case letters end on the letter before the interval.
fn cut_whole(mut whole: FastaRecord, offset: usize, before: usize) -> FastaRecord {
    let mut uncut = vec![b'A'; offset];
    uncut[offset - before..].make_ascii_lowercase();
    uncut.extend_from_slice(&whole.sequence);
    for &(left, right) in &whole.lowercase_masks {
        uncut[offset + left as usize..=offset + right as usize].make_ascii_lowercase();
    }
    let source = whole.source.as_deref_mut().unwrap();
    source.cut_from = offset as u32;
    source.uncut_length = uncut.len() as u32;
    source.set_uncut(uncut);
    whole
}

// A chunk restricts the runs it reads from its letters in the record and the one before
// them as it would restrict all the runs of the record, also runs that cross the ends of those
// letters, at offsets 0, 1 and 2,500.
#[test]
fn a_chunks_runs_read_near_it_restrict_as_all_the_records_runs() {
    use crate::algorithm::blastn::query_split::{restrict_record_masks, ChunkQuery};
    use crate::utils::dust::MaskedInterval;
    let mut whole = whole();
    whole
        .lowercase_masks
        .extend([(9_700, 9_710), (19_405, 19_415), (19_700, 19_720)]);
    whole.lowercase_masks.sort_unstable();
    for (offset, before) in [(0, 0), (1, 1), (2_500, 0), (2_500, 1), (2_500, 3)] {
        let cut = cut_whole(whole.clone(), offset, before);
        let letters = cut.source.as_deref().unwrap().uncut_letters().unwrap();
        let runs: Vec<_> = crate::algorithm::common::masks::lowercase_runs(letters)
            .into_iter()
            .map(|(a, b)| MaskedInterval::new(a as usize, b as usize + 1))
            .collect();
        for (start, end) in [
            (0, 10_002),
            (9_705, 19_707),
            (19_410, 30_000),
            (99, 101),
            (299, 300),
            (9_701, 9_702),
        ] {
            let part = ChunkQuery {
                query: 0,
                from: start,
                to: end,
            };
            let all: Vec<_> = restrict_record_masks(&runs, &part, offset)
                .into_iter()
                .map(|mask| (mask.start as i32, mask.end as i32 - 1))
                .collect();
            assert_eq!(
                x_chunk_record(&cut, start, end).lowercase_masks,
                all,
                "offset {offset} before {before} {start}..{end}"
            );
        }
    }
}

// `-query_loc`: a record cut 2,500 letters into its record keeps a run in a chunk only in
// `[start + 2,500, end - 1]` of the record (the run in the last chunk's last letters is
// dropped, those inside stay), the run that ends on the letter before the interval masks the
// first chunk's first letter (a record without its whole letters cannot), and no chunk copies
// the record's whole letters.
#[test]
fn a_cut_records_chunks_restrict_the_runs_in_the_record() {
    let mut whole = whole();
    whole.lowercase_masks.remove(0);
    let plain: Vec<_> = [(9_705, 19_707), (29_000, 30_000)]
        .iter()
        .map(|&(start, end)| x_chunk_record(&whole, start, end).lowercase_masks.clone())
        .collect();
    let whole = cut_whole(whole, 2_500, 3);
    let mut runs_cut_only = whole.clone();
    runs_cut_only.source.as_deref_mut().unwrap().uncut = None;
    let first = x_chunk_record(&whole, 0, 10_002);
    assert_eq!(first.lowercase_masks, vec![(0, 0), (100, 300)]);
    assert_eq!(
        x_chunk_record(&runs_cut_only, 0, 10_002).lowercase_masks,
        vec![(100, 300)]
    );
    let inside = x_chunk_record(&whole, 9_705, 19_707);
    assert_eq!(inside.lowercase_masks, plain[0]);
    assert!(!plain[1].is_empty());
    let last = x_chunk_record(&whole, 29_000, 30_000);
    assert!(last.lowercase_masks.is_empty());
    for chunk in [first, inside, last] {
        let source = chunk.source.as_deref().unwrap();
        assert!(source.uncut.is_none());
        assert_eq!(
            (
                source.cut_from,
                source.uncut_length,
                chunk.placement().offset
            ),
            (2_500, 32_500, 2_500)
        );
    }
}

/// `whole()` as a query whose ids repeat an earlier record's, read within that record's letters
/// (`past_end` `None`) or past its end: its own record's lower-case runs `runs` (record
/// coordinates, `RecordSource::own_runs`) and `offset` letters of a `-query_loc` cut. The fields
/// that the other records' masks come from hold decoys: a mask made from them is wrong.
fn repeat_whole(runs: &[(i32, i32)], offset: usize, past_end: Option<usize>) -> FastaRecord {
    use crate::algorithm::blastx::input::LettersAround;
    use crate::blastinput::query_batch::RepeatQuery;
    let mut whole = whole();
    whole.lowercase_masks = vec![(50, 60), (10_000, 10_001)];
    let source = whole.source.as_deref_mut().unwrap();
    source.cut_from = offset as u32;
    source.uncut_length = 40_000;
    source.set_repeat_uncut(vec![b'a'; 40_000], runs.to_vec());
    whole.around = Some(Box::new(LettersAround {
        before: Vec::new(),
        after: Vec::new(),
        repeat: Some(RepeatQuery {
            past_end,
            first_input: 0,
            first_length: 40_000,
        }),
    }));
    whole
}

/// The runs of a repeat's own record that the chunk tests read: at the start of the record, in
/// the first chunk before and across 2,500 and 2,510, ending before the second chunk's start,
/// across the first chunk's end, inside the second, across the start of the third and the end of
/// the second, a letter alone, and at the end of the record.
const REPEAT_RUNS: [(i32, i32); 10] = [
    (0, 9),
    (100, 299),
    (2_400, 2_510),
    (9_690, 9_704),
    (9_995, 10_003),
    (12_100, 12_204),
    (19_400, 19_420),
    (19_700, 19_720),
    (20_000, 20_000),
    (29_990, 29_999),
];

// A query read within its earlier record's letters has the runs of its own record, restricted
// to each chunk as NCBI restricts them (`restrict_masks`: a run survives only in `[start +
// offset, end - 1]` of the record and is one letter longer inside the chunk, a run that
// starts on the chunk's last letter is dropped, one that ends on the letter before the interval
// masks the chunk's first letter), at offset 0 and at 2,500 (a `-query_loc` cut). Values by hand
// from that rule. A mask made from the decoys (the record's other masks, the earlier record's
// letters) or from the runs cut to the chunk's own letters (which lose the run that ends on the
// letter before it) differs in every chunk.
#[test]
fn a_repeats_chunk_masks_are_the_restricted_runs_of_its_own_record() {
    let chunks = |offset: usize| {
        let whole = repeat_whole(&REPEAT_RUNS, offset, None);
        [
            (0, 10_002),
            (9_705, 19_707),
            (19_410, 30_000),
            (19_990, 20_001),
            (19_990, 20_002),
        ]
        .map(|(start, end)| x_chunk_masks(&whole, start, end))
    };
    assert_eq!(
        chunks(0),
        [
            vec![
                (0, 10),
                (100, 300),
                (2_400, 2_511),
                (9_690, 9_705),
                (9_995, 10_001)
            ],
            vec![(290, 299), (2_395, 2_500), (9_695, 9_716), (9_995, 10_001)],
            vec![(0, 11), (290, 311), (590, 591), (10_580, 10_589)],
            vec![],
            vec![(10, 11)],
        ]
    );
    assert_eq!(
        chunks(2_500),
        [
            vec![(0, 11), (7_190, 7_205), (7_495, 7_501)],
            vec![(0, 0), (7_195, 7_216), (7_495, 7_501)],
            vec![(8_080, 8_089)],
            vec![],
            vec![],
        ]
    );
}

// The same masks as the restriction of all the record's runs, at the offsets 0, 1 and 2,500, in
// chunks that hold, cross and miss the runs, also chunks of one and two letters: the runs that
// the chunk reads (the letters of its range in the record and the one before) lose nothing of
// what the whole list gives.
#[test]
fn a_repeats_chunk_masks_equal_the_restriction_of_all_its_runs() {
    use crate::algorithm::blastn::query_split::{restrict_record_masks, ChunkQuery};
    use crate::utils::dust::MaskedInterval;
    let all: Vec<_> = REPEAT_RUNS
        .iter()
        .map(|&(a, b)| MaskedInterval::new(a as usize, b as usize + 1))
        .collect();
    for offset in [0, 1, 2_500] {
        let record = repeat_whole(&REPEAT_RUNS, offset, None);
        for (start, end) in [
            (0, 10_002),
            (9_705, 19_707),
            (19_410, 30_000),
            (99, 101),
            (299, 300),
            (298, 300),
            (9_701, 9_702),
            (12_203, 12_206),
            (29_998, 30_000),
        ] {
            let part = ChunkQuery {
                query: 0,
                from: start,
                to: end,
            };
            let expected: Vec<_> = restrict_record_masks(&all, &part, offset)
                .into_iter()
                .map(|mask| (mask.start as i32, mask.end as i32 - 1))
                .collect();
            assert_eq!(
                x_chunk_masks(&record, start, end),
                expected,
                "offset {offset} {start}..{end}"
            );
        }
    }
}

// A query read past its earlier record's end has no masks in any chunk, whatever runs its own
// record has: NCBI's set-up fails on it before it adds them (`LettersAround::repeat`). The chunk
// record keeps no runs of the whole record either.
#[test]
fn a_repeat_read_past_its_earlier_records_end_has_no_chunk_masks() {
    for offset in [0, 2_500] {
        let past = repeat_whole(&REPEAT_RUNS, offset, Some(30_000));
        let within = repeat_whole(&REPEAT_RUNS, offset, None);
        for (start, end) in [(0, 10_002), (9_705, 19_707), (19_410, 30_000)] {
            assert!(
                x_chunk_masks(&past, start, end).is_empty(),
                "{start}..{end}"
            );
            assert!(
                !x_chunk_masks(&within, start, end).is_empty(),
                "{start}..{end}"
            );
            let chunk = x_chunk_record(&within, start, end);
            assert!(chunk.source.as_deref().unwrap().own_runs().is_none());
        }
    }
}
