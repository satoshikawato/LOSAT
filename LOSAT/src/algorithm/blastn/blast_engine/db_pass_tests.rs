use super::*;

thread_local! {
    /// The switch for the searches of this thread (`None`: the variable's).
    pub(super) static ON: std::cell::Cell<Option<bool>> = const { std::cell::Cell::new(None) };
    /// The most initial hits of a pass's guesses (`LiveBatches::most_guessed`), in place of the mixer's.
    pub(super) static MOST: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
    /// What the passes of each search of this thread did, in the order of the searches' ends.
    pub(super) static SEEN: std::cell::RefCell<Vec<Counts>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Runs `search`, one search, with the switch `on` and with `most` for the most initial hits of the
/// guesses (`None`: the mixer's). Gives what `search` gives, and the passes, the guesses, those taken,
/// those refused and those given up.
pub(in super::super) fn with_passes<R>(
    on: bool,
    most: Option<u64>,
    search: impl FnOnce() -> R,
) -> (R, [u64; 5]) {
    ON.set(Some(on));
    MOST.set(most);
    SEEN.take();
    let found = search();
    ON.set(None);
    MOST.set(None);
    let seen = SEEN.take();
    assert_eq!(seen.len(), 1, "one search on this thread");
    let Counts {
        passes,
        guesses,
        taken,
        refused,
        dropped,
    } = seen[0];
    (found, [passes, guesses, taken, refused, dropped])
}

/// A pass of the loop's first batch, 5,000 letters, and of guesses with `before_last` letters before
/// their last record, cut at 39,000 letters. The target of a small database is 1,000,000 hits.
fn live(sizes: LoopBatchSizes, before_last: &[u64], most_guessed: u64) -> LiveBatches {
    LiveBatches {
        count: AtomicUsize::new(before_last.len() + 1),
        extensions: BatchExtensions::new(),
        sizes,
        before_last: before_last.to_vec(),
        most_guessed,
        query_ends: (1..=before_last.len() + 1)
            .map(|batch| 10 * batch)
            .collect(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:65-81
// The first guess that the counts so far show the loop will not cut, or that the guesses' own hits rule
// out, ends the batches that are searched still.
#[test]
fn the_counts_so_far_say_which_guesses_are_likely() {
    let mixed = || LoopBatchSizes::of_blastn_app(0, 39_000, 90_000);
    let pass = live(mixed(), &[38_100, 38_100, 20_000], 2_000_000);
    // Nothing is counted yet, or too little for any size but the largest.
    assert_eq!(pass.likely(&[0; 4]), 4);
    assert_eq!(pass.likely(&[1, 0, 0, 0]), 4);
    // 5e9 / 131,230 is 38,101.04 letters, one more than before the last record, and 5e9 / 131,231 is
    // 38,100.7.
    assert_eq!(pass.likely(&[131_229, 0, 0, 0]), 4);
    assert_eq!(pass.likely(&[131_230, 0, 0, 0]), 1);
    // After a batch of the largest size: 39e9 / 1,023,595 is 38,101.01 letters, 39e9 / 1,023,596 less.
    assert_eq!(pass.likely(&[100_000, 1_023_594, 0, 0]), 4);
    assert_eq!(pass.likely(&[100_000, 1_023_595, 0, 0]), 2);
    // The third guess ends earlier: 39e9 / 1,300,000 is 30,000 letters.
    assert_eq!(pass.likely(&[100_000, 900_000, 900_000, 0]), 4);
    assert_eq!(pass.likely(&[100_000, 600_000, 1_299_999, 0]), 4);
    // The guesses' hits together, the last one's too.
    assert_eq!(pass.likely(&[100_000, 900_000, 900_000, 200_000]), 4);
    assert_eq!(pass.likely(&[100_000, 900_000, 900_000, 200_001]), 3);
    assert_eq!(pass.likely(&[100_000, 900_000, 1_100_001, 0]), 2);
    // A guess of one record is cut at every size.
    let one = live(mixed(), &[0], u64::MAX);
    assert_eq!(one.likely(&[2_000_000_000, 5_000_000_000, 0, 0]), 2);
    // A fixed size does not follow the counts.
    let fixed = live(LoopBatchSizes::Fixed(20_000), &[19_999; 3], u64::MAX);
    assert_eq!(fixed.likely(&[u64::MAX / 8; 4]), 4);
}

/// Blocks add their counts, and a batch given up at the start of one stays so.
#[test]
fn a_guess_given_up_is_not_searched_again_in_its_pass() {
    let sizes = LoopBatchSizes::of_blastn_app(0, 39_000, 90_000);
    let pass = live(sizes, &[38_100; 3], 1_000);
    assert_eq!(pass.begin_block(), BatchSet::first_of(4));
    pass.block_searched(&[50, 400, 600, 0]);
    // (The guesses' hits are at the bound.)
    assert_eq!(
        (pass.begin_block(), pass.queries()),
        (BatchSet::first_of(4), 40)
    );
    pass.block_searched(&[0, 0, 0, 1]);
    assert_eq!(
        (pass.begin_block(), pass.queries()),
        (BatchSet::first_of(3), 30)
    );
    pass.block_searched(&[0, 0, 1, 0]);
    assert_eq!(
        (pass.begin_block(), pass.queries()),
        (BatchSet::first_of(2), 20)
    );
    // The first guess has its two targets left.
    pass.block_searched(&[0, 600, 0, 0]);
    assert_eq!(
        (pass.begin_block(), pass.queries()),
        (BatchSet::first_of(2), 20)
    );
    pass.block_searched(&[0, 1, 0, 0]);
    let first = pass.begin_block();
    assert!(first.has(0) && !first.has(1));
    assert_eq!((pass.searched(), pass.queries()), (first, 10));
}
