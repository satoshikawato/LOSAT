use super::*;
use crate::algorithm::pssm_search::lookup::build_pssm_lookup;

fn profile<'a>(
    rows: &'a QueryPssm,
    table: &'a BlastAaLookupTable,
    karlin: &'a KarlinParams,
    window: i32,
) -> PssmPrelim<'a, QueryPssm> {
    PssmPrelim {
        rows,
        triplets: None,
        lookup: table,
        word_size: 3,
        window,
        x_dropoff: 12,
        word_cutoff: 16,
        hit_cutoff: 22,
        gap_open: 11,
        gap_extend: 1,
        x_drop_gapped: 25,
        karlin,
        stats: EvalueStats::new(None, 10_000),
        prelim_evalue: 1.0,
        link: None,
        subject_besthit: false,
    }
}

fn rows_of(letters: &[u8]) -> QueryPssm {
    QueryPssm::new(
        letters
            .iter()
            .map(|&letter| {
                let mut row = [-5; BLASTAA_SIZE];
                row[usize::from(letter)] = 6;
                row
            })
            .collect(),
    )
}

#[test]
fn joined_pssm_keeps_every_posting_at_block_and_overflow_boundaries() {
    // The first word has 15 hits, the second 16. The last word of
    // profile 3 starts at 1023, beyond the compact offsets.
    let rows: Vec<_> = [(8, 8), (6, 6), (5, 6), (4, 4)]
        .into_iter()
        .enumerate()
        .map(|(lane, (a, b))| {
            let mut sequence = vec![1; a];
            sequence.extend(vec![2; b]);
            if lane == 3 {
                sequence.resize(1023, 3);
                sequence.extend([27, 27, 27]);
            }
            rows_of(&sequence)
        })
        .collect();
    let tables: Vec<_> = rows.iter().map(|r| build_pssm_lookup(r, 3, 18)).collect();
    let karlin = KarlinParams::default();
    let profiles: Vec<_> = rows
        .iter()
        .zip(&tables)
        .map(|(r, t)| profile(r, t, &karlin, 40))
        .collect();
    let mut subject = vec![1; 35];
    subject.extend([2; 35]);
    subject.extend([27; 35]);
    // Exhaust the complete NCBIstdaa three-letter alphabet, empty
    // words included. The transitions also supply mixed-length lists.
    for a in 0..28 {
        for b in 0..28 {
            for c in 0..28 {
                subject.extend([a, b, c]);
            }
        }
    }
    for width in 2..=4 {
        let masks = [63, 63, 63, 2047];
        let group = JoinedPssm::new(&profiles[..width], &masks[..width]).unwrap();
        let mut actual = Vec::new();
        group.scan(&subject, |lane, q, s| actual.push((lane, q, s)));
        let mut expected = Vec::new();
        for (s, word) in subject.windows(3).enumerate() {
            let key =
                (usize::from(word[0]) << 10) | (usize::from(word[1]) << 5) | usize::from(word[2]);
            for (lane, table) in tables[..width].iter().enumerate() {
                for &q in table.get_hits(key) {
                    expected.push((lane, q, s as i32));
                }
            }
        }
        assert_eq!(actual, expected);
        if width == 4 {
            assert_eq!(group.words[1057] & 15, 15);
            assert!(actual.iter().any(|&(lane, q, _)| lane == 3 && q == 1023));
        }
    }
}

// Compare every coordinate, frame, raw score and E-value bit pattern.
fn compare_lists(
    actual: &Result<Option<BlastpHspList<XPrelimHsp>>, WindowPastPssm>,
    expected: &Result<Option<BlastpHspList<XPrelimHsp>>, WindowPastPssm>,
) {
    match (actual, expected) {
        (Ok(None), Ok(None)) => {}
        (Err(a), Err(b)) => assert_eq!(a, b),
        (Ok(Some(a)), Ok(Some(b))) => {
            assert_eq!(a.oid, b.oid);
            assert_eq!(a.query_index, b.query_index);
            assert_eq!(a.best_evalue.to_bits(), b.best_evalue.to_bits());
            let fields = |item: &XPrelimHsp| {
                let h = item.hsp;
                (
                    [
                        h.query_start,
                        h.query_end,
                        h.subject_start,
                        h.subject_end,
                        h.gapped_query_start,
                        h.gapped_subject_start,
                        h.raw_score,
                        h.query_context,
                        h.query_frame,
                        h.subject_frame,
                    ],
                    h.query_length,
                    h.q_idx,
                    h.s_idx,
                    item.e_value.to_bits(),
                )
            };
            assert!(a.hsps.iter().map(fields).eq(b.hsps.iter().map(fields)));
        }
        _ => panic!("joined result {actual:?}, expected {expected:?}"),
    }
}

#[test]
fn joined_pssm_matches_independent_profiles_and_diagonal_resets() {
    fn transferable<T: Send + Sync>() {}
    transferable::<OwnedPssmPrelim>();
    let karlin = KarlinParams::default();
    let sequences: Vec<Vec<u8>> = [35, 61, 80, 96]
        .into_iter()
        .enumerate()
        .map(|(lane, len)| {
            (0..len)
                .map(|i| (1 + (i * 7 + i / 11 + lane) % 20) as u8)
                .collect()
        })
        .collect();
    let rows: Vec<_> = sequences.iter().map(|s| rows_of(s)).collect();
    let tables: Vec<_> = rows.iter().map(|r| build_pssm_lookup(r, 3, 18)).collect();
    let mut subjects = vec![vec![], vec![1], vec![1, 8], vec![1, 8, 15], vec![27; 65]];
    subjects.extend(sequences);
    for uniform in [false, true] {
        let masks = if uniform {
            [255; 4]
        } else {
            [63, 127, 127, 255]
        };
        let windows = if uniform { [40; 4] } else { [20, 32, 40, 48] };
        let profiles: Vec<_> = (0..4)
            .map(|lane| {
                let mut p = profile(&rows[lane], &tables[lane], &karlin, windows[lane]);
                p.subject_besthit = lane % 2 == 0;
                p.x_dropoff = 4 * lane as i32;
                p.word_cutoff += lane as i32;
                p.stats.search_space += lane as i64;
                p
            })
            .collect();
        let owned: Vec<_> = profiles.iter().map(OwnedPssmPrelim::new).collect();
        let views: Vec<_> = owned.iter().map(OwnedPssmPrelim::borrowed).collect();
        let batch = JoinedPssm::new(&views, &masks).unwrap();
        let mut scratch = batch.scratch();
        let mut scalar: Vec<_> = (0..4).map(|_| PssmSubjectScratch::new()).collect();
        let mut diagonals: Vec<_> = masks
            .iter()
            .map(|&m| vec![DiagStruct::default(); m as usize + 1])
            .collect();
        // Cross the reset threshold partway through the common-window run.
        let first = i32::MAX / 4 - 150;
        batch.reset_for_block(&mut scratch, first);
        let mut offsets = if uniform { [first; 4] } else { windows };
        let mut found = [false; 4];
        for (oid, letters) in subjects.iter().enumerate() {
            let len = letters.len();
            let mut seq = vec![0];
            seq.extend_from_slice(letters);
            seq.push(0);
            let mut actual = Vec::new();
            batch.search_subject(&mut scratch, oid as u32, &seq, len, |lane, result| {
                assert_eq!(lane, actual.len());
                actual.push(result);
            });
            assert_eq!(actual.len(), 4);
            for (lane, p) in profiles.iter().enumerate() {
                let expected = if len == 0 {
                    Ok(None)
                } else {
                    let result = p.search_subject(
                        &mut scalar[lane],
                        &mut [],
                        &mut diagonals[lane],
                        masks[lane],
                        offsets[lane],
                        oid as u32,
                        &seq,
                        len,
                    );
                    if offsets[lane] >= i32::MAX / 4 {
                        offsets[lane] = windows[lane];
                        diagonals[lane].fill(DiagStruct::clear(windows[lane]));
                    } else {
                        offsets[lane] += len as i32 + windows[lane];
                    }
                    result
                };
                compare_lists(&actual[lane], &expected);
                found[lane] |= matches!(expected, Ok(Some(_)));
                assert_eq!(scratch.offsets[lane], offsets[lane]);
                let slice = batch.starts[lane]..batch.starts[lane + 1];
                assert_eq!(&scratch.diagonals[slice], diagonals[lane].as_slice());
            }
        }
        assert!(found.iter().all(|&hit| hit));
        batch.reset(&mut scratch);
        assert_eq!(scratch.offsets, windows);
        assert!(scratch
            .diagonals
            .iter()
            .all(|d| *d == DiagStruct::default()));
    }
}

#[test]
fn joined_pssm_rejects_incompatible_scan_shapes() {
    let rows = rows_of(&[1, 2, 3, 4]);
    let table = build_pssm_lookup(&rows, 3, 18);
    let karlin = KarlinParams::default();
    let mut profiles: Vec<_> = (0..5)
        .map(|_| profile(&rows, &table, &karlin, 40))
        .collect();
    assert!(JoinedPssm::new(&profiles[..1], &[63]).is_none());
    assert!(JoinedPssm::new(&profiles, &[63; 5]).is_none());
    assert!(JoinedPssm::new(&profiles[..2], &[63]).is_none());
    profiles[0].window = 0;
    assert!(JoinedPssm::new(&profiles[..2], &[63, 63]).is_none());
    profiles[0].window = 40;
    profiles[1].word_size = 2;
    assert!(JoinedPssm::new(&profiles[..2], &[63, 63]).is_none());
}
