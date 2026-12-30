use super::*;

fn scan_ranges_of(letters: &[u8]) -> Vec<(i32, i32)> {
    super::scan_ranges(lowercase_runs(letters).into_iter(), letters.len())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:211-213 (cited at
// `scan_ranges`): the left end is the last letter of the run before, included.
#[test]
fn scan_ranges_run_from_the_last_lower_case_letter() {
    assert!(scan_ranges_of(b"MKV").is_empty());
    assert_eq!(scan_ranges_of(b"MKvvA"), [(0, 2), (3, 5)]);
    assert_eq!(scan_ranges_of(b"mKVvA"), [(0, 0), (0, 3), (3, 5)]);
    assert_eq!(scan_ranges_of(b"MKv"), [(0, 2), (2, 3)]);
    assert_eq!(scan_ranges_of(b"mkv"), [(0, 0), (2, 3)]);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:246-310 (cited at
// `chunk_scans`): an 11,200,000-letter subject is cut at 4,999,900 and 9,999,800. A chunk
// starts with the last range of the chunk before; when that range reaches into it by fewer
// letters than a word, its one-hit scan stops at once (aa_ungapped.c:762-766) and its two-hit
// scan takes one word (`:499-500`).
#[test]
fn each_chunk_starts_its_own_scan() {
    let length = 11_200_000;
    // A run of 4,999,890..=5,000,050: the second chunk's first range starts 150 letters in,
    // and the scan is that of the whole subject.
    let wide = [(0, 4_999_890), (5_000_050, length)];
    for raise in [false, true] {
        assert_eq!(
            chunk_scans(&wide, length, 3, raise),
            (vec![(0, 4_999_887), (5_000_050, length - 3)], vec![])
        );
    }
    // A run of 4,999,902..=5,000,001: the second chunk's first range is its letters 0..2.
    let short = [(0, 4_999_902), (5_000_001, length)];
    assert_eq!(
        chunk_scans(&short, length, 3, false),
        (vec![(0, 4_999_899), (9_999_800, length - 3)], vec![])
    );
    assert_eq!(
        chunk_scans(&short, length, 3, true),
        (
            vec![(0, 4_999_900), (5_000_001, length - 3)],
            vec![4_999_900]
        )
    );
    // A run of 4,999,800..=9,999,999 covers the second chunk (SUBJECT_SPLIT_NO_RANGE).
    let covered = [(0, 4_999_800), (9_999_999, length)];
    for raise in [false, true] {
        assert_eq!(
            chunk_scans(&covered, length, 3, raise),
            (vec![(0, 4_999_797), (9_999_999, length - 3)], vec![])
        );
    }
    // 5,000,001 letters: a second chunk of 101 letters, whose first range is 0..2.
    let tail = [(0, 4_999_902), (5_000_000, 5_000_001)];
    assert_eq!(
        chunk_scans(&tail, 5_000_001, 3, false),
        (vec![(0, 4_999_899)], vec![])
    );
    assert_eq!(
        chunk_scans(&tail, 5_000_001, 3, true),
        (vec![(0, 4_999_900)], vec![4_999_900])
    );
}

#[test]
fn cut_chunk_soft_ranges_saturates_when_first_chunk_is_masked() {
    let ranges = [(5_000_100, 5_000_500)];
    let mut sm_index = 0usize;
    let mut out = Vec::new();
    assert!(!cut_chunk_soft_ranges(
        &ranges,
        &mut sm_index,
        0,
        MAX_DBSEQ_LEN as i32,
        &mut out
    ));
    assert_eq!(sm_index, 0);
    assert!(out.is_empty());
    assert!(cut_chunk_soft_ranges(
        &ranges,
        &mut sm_index,
        4_999_900,
        600,
        &mut out
    ));
    assert_eq!(out, [(200, 600)]);
}

// The chunk model of the past-end refusal (`blastinput::db_mask::first_past_scan` reads
// `common::translated_chunks::soft_chunk_cuts` for the protein programs too) gives the chunks of
// the masked search (`prelim_kernel`'s loop: `HardSplitState` of the whole subject and
// `cut_chunk_soft_ranges`, for a subject longer than `MAX_DBSEQ_LEN`), with masks stored in order
// and out of order, a chunk without a range and `Int4` ends below 0 or past the subject; the clamp
// of the soft ranges (`core::subject_split::clip_to_residues`, `db_mask_search::SubjectPlan::soft`)
// leaves the chunks of a searched (not refused) subject as they are.
#[test]
fn soft_chunks_follow_the_past_end_model_and_the_clamp() {
    use crate::algorithm::common::translated_chunks::soft_chunk_scan_ranges;
    use crate::core::subject_split::{clip_to_residues, complement_masks};
    let search = |length: usize, ranges: &[(i32, i32)]| {
        let mut split = HardSplitState::default();
        split.start(length, vec![(0, length as i32)], false);
        let mut sm_index = 0usize;
        let mut chunk = Vec::new();
        let mut found = Vec::new();
        while let Some(hard) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
            if cut_chunk_soft_ranges(
                ranges,
                &mut sm_index,
                hard.offset as i32,
                hard.length,
                &mut chunk,
            ) {
                found.push((hard.offset, chunk.clone()));
            }
        }
        found
    };
    let model = |length: usize, ranges: &[(i32, i32)]| {
        soft_chunk_scan_ranges(ranges, length)
            .unwrap()
            .into_iter()
            .map(|(chunk, ranges)| (chunk.offset, ranges))
            .collect::<Vec<_>>()
    };
    // Subjects longer than `MAX_DBSEQ_LEN` (the shorter ones take their ranges whole).
    let cases: [(usize, &[(u32, u32)]); 4] = [
        (12_000_000, &[(100, 204), (11_000_000, 11_000_010)]),
        (12_000_000, &[(100, 10_500_000)]),
        (
            6_000_000,
            &[
                (3_000_000_000, 1_000_000_000),
                (3_000_000_000, 50),
                (100, 200),
            ],
        ),
        (
            12_000_000,
            &[
                (100, 5_200_000),
                (4_000_000, 3_000_000_000),
                (5_500_000, 5_600_000),
            ],
        ),
    ];
    for (length, masks) in cases {
        let mut ranges = Vec::new();
        complement_masks(masks, length, &mut ranges);
        let found = search(length, &ranges);
        assert_eq!(found, model(length, &ranges), "{length} {masks:?}");
        let clamped: Vec<_> = ranges
            .iter()
            .map(|&range| clip_to_residues(range, 0, length))
            .collect();
        assert_eq!(
            search(length, &clamped),
            found,
            "clamped {length} {masks:?}"
        );
    }
}
