use super::*;
use crate::algorithm::rps_search::scan::{
    s_place, word_count, RpsBuckets, RpsDiagonals, RpsWordList,
};
use crate::seqdb::rps::tests::write_wide_volume;
use crate::seqdb::rps::RPS_BACKBONE_SIZE;
use crate::utils::test_dir::TempDir;

/// The rows of `write_wide_volume`'s two profiles, and their lengths.
const ROWS: usize = 140_102;
const LENGTHS: [u32; 2] = [140_000, 100];
/// The first entry of the bucket 64.
const G1: i32 = 2 + 64 * 2048;

/// The words of the subjects below: `[1, 2, 3]` is `A`, its rotations `B` and `C`, `[4, 4, 4]` is `D`.
const A: usize = 1 << 10 | 2 << 5 | 3;
const B: usize = 2 << 10 | 3 << 5 | 1;
const C: usize = 3 << 10 | 1 << 5 | 2;
const D: usize = 4 << 10 | 4 << 5 | 4;

const WITH_A: &[u8] = &[1, 2, 3];
const WITH_ABC: &[u8] = &[1, 2, 3, 1, 2];
const WITH_D: &[u8] = &[4, 4, 4, 4];

fn check<'a>(files: &'a RpsVolumeFiles, checked: Option<&'a CheckedMarks>) -> CellCheck<'a> {
    CellCheck {
        files,
        checked,
        program: "RPSTBLASTN",
    }
}

fn refusal(word: usize) -> String {
    format!(
        "a profile database whose .loo word {word} names a position outside the profiles' rows is not supported by LOSAT's RPSTBLASTN"
    )
}

fn marked(marks: &CheckedMarks) -> Vec<usize> {
    (0..RPS_BACKBONE_SIZE)
        .filter(|&word| marks.contains(word))
        .collect()
}

/// Every hit of a scan of `subject` in NCBI's order, as (row of the word's first letter, query
/// offset).
fn scanned(table: &RpsTable<'_>, subject: &[u8]) -> Vec<(u32, u32)> {
    let words = word_count(subject.len());
    let all = RpsDiagonals {
        first: 1 - words as i32,
        width: 0,
        every: None,
    };
    let mut list = RpsWordList::default();
    list.make(table, subject, 0..words, ROWS, all, &mut { usize::MAX });
    let mut buckets = RpsBuckets::default();
    buckets.open(0..ROWS);
    buckets.fill(table.overflow, &mut list, 0, (0, u32::MAX), usize::MAX);
    let mut hits = Vec::new();
    buckets.drain(|block| {
        for &entry in block.entries {
            let s = block.s_base + s_place(entry);
            hits.push((block.query_offset(entry, s, 0), s));
        }
    });
    hits
}

#[test]
fn the_words_asked_are_those_of_the_scan() {
    let cases: [(&[u8], &[usize]); 7] = [
        (&[], &[]),
        (&[1], &[]),
        (&[1, 2], &[]),
        (WITH_A, &[A]),
        (WITH_ABC, &[A, B, C]),
        (WITH_D, &[D, D]),
        (&[27, 27, 27], &[27 << 10 | 27 << 5 | 27]),
    ];
    for (subject, words) in cases {
        assert_eq!(subject_words(subject).collect::<Vec<_>>(), words);
    }
}

// A cell is checked where a subject first has its word and marked, an absent word is not; the same
// marks serve the volume's next mapping (rpstblastn's windows), which does not read its hits again.
#[test]
fn a_cell_is_checked_once_in_the_run() {
    let dir = TempDir::unique("rps-cell-once");
    let ascending: &[i32] = &[10, 20, 30, G1, G1 + 4];
    let base = write_wide_volume(&dir, &[(A, &[7]), (C, ascending), (D, &[9, 10])]);
    let marks = CheckedMarks::new(RPS_BACKBONE_SIZE);
    let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
    let table = check(&files, Some(&marks)).table_for(WITH_A).unwrap();
    assert_eq!(table.cells.as_ptr(), files.file_table().0.as_ptr());
    assert_eq!(marked(&marks), [A]);
    check(&files, Some(&marks)).table_for(WITH_ABC).unwrap();
    assert_eq!(marked(&marks), [A, C]);
    drop(files);
    // The same cells with a hit outside the rows: only new marks read them.
    let bad: &[i32] = &[10, 20, 30, G1, 150_000];
    let base = write_wide_volume(&dir, &[(A, &[0]), (C, bad), (D, &[9, 10])]);
    let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
    check(&files, Some(&marks)).table_for(WITH_ABC).unwrap();
    let fresh = CheckedMarks::new(RPS_BACKBONE_SIZE);
    for checked in [Some(&fresh), None] {
        let error = check(&files, checked).table_for(WITH_ABC).err().unwrap();
        assert_eq!(error.to_string(), refusal(A));
    }
}

// A bad cell refuses the subjects that have its word, each time (it is not marked), and no other.
#[test]
fn a_bad_cell_is_refused_where_it_is_met() {
    let dir = TempDir::unique("rps-cell-bad");
    for bad in [
        &[ROWS as i32][..],
        &[1],
        &[-7],
        &[10, 20, 30, 40, ROWS as i32],
    ] {
        let base = write_wide_volume(&dir, &[(A, &[7]), (B, bad), (D, &[9, 10])]);
        let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
        let marks = CheckedMarks::new(RPS_BACKBONE_SIZE);
        let check = check(&files, Some(&marks));
        for _ in 0..2 {
            let table = check.table_for(WITH_A).unwrap();
            assert_eq!(scanned(&table, WITH_A), [(5, 0)]);
            check.table_for(WITH_D).unwrap();
            let error = check.table_for(WITH_ABC).err().unwrap();
            assert_eq!(error.to_string(), refusal(B), "{bad:?}");
        }
        assert_eq!(marked(&marks), [A, D]);
    }
    // The last row that a word can end at.
    let base = write_wide_volume(&dir, &[(A, &[2, ROWS as i32 - 1])]);
    let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
    check(&files, None).table_for(WITH_A).unwrap();
}

// A cell whose hits are not ascending, met after other subjects got the file's table: theirs does
// not change, the later one gets the sorted copy, and `file_table` keeps the order of the cell. A
// bad cell beside it is refused still.
#[test]
fn an_unordered_cell_met_late_gives_its_scan_the_sorted_table() {
    let dir = TempDir::unique("rps-cell-late");
    let unordered: &[i32] = &[G1 + 5, 12, 10, G1 + 3, 11];
    let base = write_wide_volume(&dir, &[(A, &[G1, G1 + 1]), (B, unordered), (D, &[1])]);
    let marks = CheckedMarks::new(RPS_BACKBONE_SIZE);
    // (Twice: a volume mapped again finds the cell again.)
    for _ in 0..2 {
        let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
        let check = check(&files, Some(&marks));
        let first = check.table_for(WITH_A).unwrap();
        let late = check.table_for(WITH_ABC).unwrap();
        let q = |entry: i32| (entry - 2) as u32;
        assert_eq!(first.cells.as_ptr(), files.file_table().0.as_ptr());
        assert_eq!(scanned(&first, WITH_A), [(q(G1), 0), (q(G1 + 1), 0)]);
        assert_ne!(late.cells.as_ptr(), first.cells.as_ptr());
        assert_eq!(
            scanned(&late, WITH_ABC),
            [
                (q(10), 1),
                (q(11), 1),
                (q(12), 1),
                (q(G1), 0),
                (q(G1 + 1), 0),
                (q(G1 + 3), 1),
                (q(G1 + 5), 1),
            ]
        );
        assert_eq!(
            scanned(&check.file_table(), &WITH_ABC[1..]),
            [
                (q(12), 0),
                (q(10), 0),
                (q(11), 0),
                (q(G1 + 5), 0),
                (q(G1 + 3), 0)
            ]
        );
        // The same copy for the next scan that has the word, the file's table for one that has not.
        let again = check.table_for(&WITH_ABC[1..]).unwrap();
        assert_eq!(again.cells.as_ptr(), late.cells.as_ptr());
        let other = check.table_for(WITH_A).unwrap();
        assert_eq!(other.cells.as_ptr(), first.cells.as_ptr());
        let error = check.table_for(&[1, 2, 3, 1, 4, 4, 4]).err().unwrap();
        assert_eq!(error.to_string(), refusal(D));
        assert_eq!(marked(&marks), [A]);
    }
}

// Threads that ask together get the tables and the refusals of one thread, and one sorted copy.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn several_threads_get_the_answers_of_one() {
    let dir = TempDir::unique("rps-cell-threads");
    let unordered: &[i32] = &[G1 + 5, 12, 10, G1 + 3, 11];
    let base = write_wide_volume(&dir, &[(A, &[G1, G1 + 1]), (B, unordered), (D, &[1])]);
    for _ in 0..20 {
        let files = RpsVolumeFiles::open(&base, &LENGTHS).unwrap();
        let marks = CheckedMarks::new(RPS_BACKBONE_SIZE);
        let barrier = std::sync::Barrier::new(4);
        let copies: Vec<usize> = std::thread::scope(|scope| {
            let threads: Vec<_> = (0..4)
                .map(|_| {
                    scope.spawn(|| {
                        let check = check(&files, Some(&marks));
                        barrier.wait();
                        let late = check.table_for(WITH_ABC).unwrap();
                        let file = check.table_for(WITH_A).unwrap();
                        assert_eq!(file.cells.as_ptr(), files.file_table().0.as_ptr());
                        assert_eq!(
                            check.table_for(WITH_D).err().unwrap().to_string(),
                            refusal(D)
                        );
                        assert_eq!(scanned(&late, WITH_ABC).len(), 7);
                        late.cells.as_ptr() as usize
                    })
                })
                .collect();
            threads.into_iter().map(|t| t.join().unwrap()).collect()
        });
        assert!(copies.iter().all(|&copy| copy == copies[0]), "{copies:?}");
        assert_ne!(copies[0], files.file_table().0.as_ptr() as usize);
        assert_eq!(marked(&marks), [A]);
    }
}
