use super::*;

const MG1655: usize = 4_641_652;
const PO157: usize = 92_721;
const EDL933: usize = 5_528_445;

// Ŝ(p) is the row of the kind at the largest probed thread count not above p.
#[test]
fn speedup_takes_the_largest_probed_thread_count_not_above_p() {
    assert_eq!(speedup_tenths(Kind::Disc, 1), 10);
    assert_eq!(speedup_tenths(Kind::Disc, 2), 17);
    assert_eq!(speedup_tenths(Kind::Disc, 3), 17);
    assert_eq!(speedup_tenths(Kind::Blastn, 4), 29);
    assert_eq!(speedup_tenths(Kind::Blastn, 15), 41);
    assert_eq!(speedup_tenths(Kind::Other, 16), 27);
    assert_eq!(speedup_tenths(Kind::Other, 128), 27);
    assert_eq!(Kind::of(true, "dc-megablast"), Kind::Disc);
    assert_eq!(Kind::of(false, "blastn"), Kind::Blastn);
    assert_eq!(Kind::of(false, "rmblastn"), Kind::Blastn);
    assert_eq!(Kind::of(false, "megablast"), Kind::Other);
    assert_eq!(Kind::of(false, "blastn-short"), Kind::Other);
}

/// The subjects of these lengths that are searched alone.
fn alone(lengths: &[usize], threads: usize, kind: Kind) -> Vec<usize> {
    let mut by_length = ByLength::default();
    lengths.iter().for_each(|&length| by_length.add(length));
    by_length.alone(threads, kind)
}

// The cells of the probe (the switch is on by default in a test run, as in the strict set,
// unless the test runs with LOSAT_X_BNFEWSUBJ=0).
#[test]
fn the_rule_follows_the_probe() {
    let chunks =
        |lengths: &[usize], threads, kind| serial_chunks(lengths.iter().copied(), threads, kind);
    let none: [usize; 0] = [];
    if !on() {
        assert_eq!(alone(&[MG1655, PO157], 16, Kind::Disc), none);
        assert!(!chunks(
            &[MAX_DBSEQ_LEN, EDL933 - MAX_DBSEQ_LEN],
            16,
            Kind::Disc
        ));
        return;
    }
    // One thread: never.
    assert!(!chunks(&[MAX_DBSEQ_LEN], 16, Kind::Disc));
    assert_eq!(alone(&[MG1655, PO157], 1, Kind::Disc), none);
    // MG1655 + pO157 and EDL933's two chunks: every kind from two threads.
    for kind in [Kind::Disc, Kind::Blastn, Kind::Other] {
        assert_eq!(alone(&[MG1655, PO157], 2, kind), [0, 1]);
        assert!(chunks(&[MAX_DBSEQ_LEN, EDL933 - MAX_DBSEQ_LEN], 2, kind));
    }
    // MG1655 + EDL933 (longest unit a 5 Mb chunk): from 4 threads, megablast from 8.
    assert_eq!(alone(&[MG1655, EDL933], 3, Kind::Disc), none);
    assert_eq!(alone(&[MG1655, EDL933], 4, Kind::Disc), [0, 1]);
    assert_eq!(alone(&[MG1655, EDL933], 4, Kind::Blastn), [0, 1]);
    assert_eq!(alone(&[MG1655, EDL933], 7, Kind::Other), none);
    assert_eq!(alone(&[MG1655, EDL933], 8, Kind::Other), [0, 1]);
    // MG1655 in 3 parts: dc-megablast and blastn from 8 threads, megablast never.
    let third = [MG1655 / 3 + 1, MG1655 / 3, MG1655 / 3];
    assert_eq!(alone(&third, 7, Kind::Disc), none);
    assert_eq!(alone(&third, 8, Kind::Disc), [0, 1, 2]);
    assert_eq!(alone(&third, 8, Kind::Blastn), [0, 1, 2]);
    assert_eq!(alone(&third, 64, Kind::Other), none);
    // MG1655 in 10 parts, a 10 Mb subject's two equal chunks at two threads: never.
    assert_eq!(alone(&[MG1655 / 10; 10], 64, Kind::Blastn), none);
    assert!(!chunks(&[MAX_DBSEQ_LEN, MAX_DBSEQ_LEN], 2, Kind::Disc));
    assert!(chunks(&[MAX_DBSEQ_LEN, MAX_DBSEQ_LEN], 4, Kind::Disc));
    // Letters past u64 do not wrap.
    assert_eq!(alone(&[usize::MAX, usize::MAX], 16, Kind::Disc), none);
}

// The rule asks each subject against the letters that are left, the longest first, wherever it
// stands: the long ones are searched alone and the many short ones stay tasks.
#[test]
fn each_subject_is_asked_against_the_letters_that_are_left() {
    let none: [usize; 0] = [];
    if !on() {
        return;
    }
    // One long subject in any place; the two of a search with one short one are both alone.
    assert_eq!(alone(&[1_000, 4_000_000], 2, Kind::Blastn), [0, 1]);
    assert_eq!(alone(&[4_000_000, 1_000], 2, Kind::Blastn), [0, 1]);
    let short = vec![1_000; 1_000];
    assert_eq!(alone(&short, 16, Kind::Blastn), none);
    for place in [0, 400, 1_000] {
        let mut lengths = short.clone();
        lengths.insert(place, 4_000_000);
        assert_eq!(alone(&lengths, 2, Kind::Blastn), [place]);
        assert_eq!(alone(&lengths, 16, Kind::Other), [place]);
    }
    // Two long ones apart among short ones, in ordinal order whichever is longer. At two threads
    // the longer one fails against the other (Ŝ 1.7), and then neither is alone.
    for (first, second) in [(2_000_000, 1_500_000), (1_500_000, 2_000_000)] {
        let mut lengths = vec![1_000; 100];
        lengths[10] = first;
        lengths[70] = second;
        assert_eq!(alone(&lengths, 4, Kind::Blastn), [10, 70]);
        assert_eq!(alone(&lengths, 2, Kind::Blastn), none);
    }
    // Equal ones: all or none, as many as Ŝ(p) holds (4.7 for blastn at 16 threads).
    assert_eq!(alone(&[70_000; 4], 16, Kind::Blastn), [0, 1, 2, 3]);
    assert_eq!(alone(&[70_000; 5], 16, Kind::Blastn), none);
    // A tie at the rule's border (17 x 10 letters are not more than 170) keeps the tasks.
    assert_eq!(alone(&[100, 70], 2, Kind::Disc), none);
    assert_eq!(alone(&[100, 69], 2, Kind::Disc), [0, 1]);
    // A subject counts with one chunk at most: 7 Mb are 5 Mb against all the letters.
    assert_eq!(alone(&[7_000_000, 1_600_000], 2, Kind::Blastn), none);
    assert_eq!(alone(&[7_000_000, 1_400_000], 2, Kind::Blastn), [0, 1]);
    // Subjects without letters are nobody's reason for the shape.
    assert_eq!(alone(&[0, 5_000, 0], 4, Kind::Blastn), [1]);
    assert_eq!(alone(&[0, 0], 4, Kind::Blastn), none);
}

// The segments cover the subjects once, in order, each subject that is searched alone by itself.
#[test]
fn the_segments_cover_the_subjects_in_order() {
    let parts = |alone: &[usize], subjects| -> Vec<(usize, usize, bool)> {
        segments(alone, subjects)
            .iter()
            .map(|segment| (segment.first, segment.end, segment.alone))
            .collect()
    };
    assert_eq!(parts(&[], 7), [(0, 7, false)]);
    assert_eq!(parts(&[], 0), [(0, 0, false)]);
    assert_eq!(parts(&[0], 7), [(0, 1, true), (1, 7, false)]);
    assert_eq!(parts(&[6], 7), [(0, 6, false), (6, 7, true)]);
    assert_eq!(
        parts(&[2, 3, 5], 7),
        [
            (0, 2, false),
            (2, 3, true),
            (3, 4, true),
            (4, 5, false),
            (5, 6, true),
            (6, 7, false)
        ]
    );
}
