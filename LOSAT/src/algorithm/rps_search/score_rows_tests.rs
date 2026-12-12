use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
// A compact reference must preserve every score, including large values
// and rows that differ only at the last code of the alphabet.
#[test]
fn all_scores_and_sentinel_positions_are_preserved() {
    let rows: Vec<Row> = (0..12_000)
        .map(|p| {
            if p % 241 == 240 {
                return [-32767; BLASTAA_SIZE];
            }
            let mut row = [7; BLASTAA_SIZE];
            row[0] = i32::MIN;
            row[1] = i32::MAX;
            row[BLASTAA_SIZE - 1] = (p % 509) - 254;
            row
        })
        .collect();
    let bank = SharedScoreRows::for_volume(&rows, 32_768).unwrap();
    assert_eq!(bank.len(), rows.len());
    assert_eq!(bank.values.len(), 510);
    for (pos, expected) in rows.iter().enumerate() {
        assert_eq!(bank.row(pos), expected);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
#[test]
fn direct_rows_remain_available_for_small_and_high_diversity_batches() {
    let rows = vec![[3; BLASTAA_SIZE]; RPS_BUCKET_SIZE * 2];
    assert!(SharedScoreRows::for_volume(&rows, 240).is_none());
    assert!(SharedScoreRows::for_volume(&rows[..256], 32_768).is_none());
    let distinct: Vec<Row> = (0..8_192).map(|p| [p; BLASTAA_SIZE]).collect();
    assert!(SharedScoreRows::for_volume(&distinct, 32_768).is_none());
    // The largest index is u16::MAX. One further value must never wrap.
    let mut rows = vec![[0; BLASTAA_SIZE]; 4 * 65_537];
    for (index, row) in rows[..65_536].iter_mut().enumerate() {
        row[3] = index as i32;
    }
    let bank = SharedScoreRows::for_volume(&rows, 32_768).unwrap();
    assert_eq!(bank.row(65_535)[3], 65_535);
    drop(bank);
    rows[65_536][3] = 65_536;
    assert!(SharedScoreRows::for_volume(&rows, 32_768).is_none());
}

// Repeated DELTA batches each hold one protein, so the row dictionary must
// outlive the mapping it was built from and retain every ambiguity score.
#[test]
fn joined_delta_rows_are_owned_and_exact_for_single_queries() {
    let rows: Vec<Row> = (0..8192)
        .map(|p| {
            let mut row = [p % 23 - 11; BLASTAA_SIZE];
            row[1] = if p % 241 == 240 { -32_767 } else { 111 };
            row
        })
        .collect();
    assert!(SharedScoreRows::for_volume(&rows, 240).is_none());
    let shared = SharedScoreRows::for_domain(&rows).unwrap();
    let expected = rows.clone();
    drop(rows);
    for (i, row) in expected.iter().enumerate() {
        assert_eq!(shared.row(i), row);
    }
    let distinct: Vec<Row> = (0..8192).map(|i| [i; BLASTAA_SIZE]).collect();
    assert!(SharedScoreRows::for_domain(&distinct).is_none());
}
