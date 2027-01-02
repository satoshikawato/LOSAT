use super::super::diag_spec::{HandOver, KeptChunk};
use super::super::query_batches::BatchChunks;
use super::super::{x_bnstream, PrelimHit};
use super::{first_of, note_first, FirstError, ListSteps, Settled};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// A list of one HSP that tells the item and the chunk.
fn list(item: usize, chunk: usize) -> Vec<PrelimHit> {
    vec![PrelimHit {
        context_idx: chunk as u32,
        query_idx: item as u32,
        query_frame: 1,
        query_context_offset: 0,
        prelim_qs: 0,
        prelim_qe: 1,
        prelim_ss: 0,
        prelim_se: 1,
        prelim_score: 1,
        seed_qs: 0,
        seed_ss: 0,
        prelim_evalue: 0.0,
    }]
}

/// What an item's search found: one whose item is odd is a long one of three chunks.
struct Found(usize);

impl super::HasFinish for Found {
    fn has_finish(&self) -> bool {
        self.0 % 2 == 1
    }
}

// The steps of a pass with two long items in the middle whose finish cannot read its sequence, the
// later one first: the error of the smaller one is the pass's, and every other item's list, of its
// chunks in order, is passed on once, in item order. Catches the error of whichever finish ends
// first, an item after a failed one that is dropped or moved, and a list passed on twice. (Without
// chunks with an HSP a long item has an empty list and no finish: item 9.)
#[test]
fn a_failed_read_in_a_finish_is_the_first_in_item_order_and_leaves_the_other_lists() {
    const ITEMS: usize = 14;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    for with_window in [true, false] {
        let unread = FirstError::default();
        let (later_failed, finishes) = (AtomicBool::new(false), AtomicUsize::new(0));
        let mut settled = Vec::new();
        let mut saved = Vec::new();
        let mut steps = ListSteps {
            settle: |item: usize, found: Found| {
                settled.push(item);
                if found.0.is_multiple_of(2) {
                    return Settled::List(list(item, 0));
                }
                let chunks = (0..3).map(|chunk| KeptChunk {
                    offset: chunk,
                    overlap: 0,
                    hits: if item == 9 {
                        Vec::new()
                    } else {
                        list(item, chunk)
                    },
                    merge_order: Vec::new(),
                    found: HandOver::Nothing,
                });
                Settled::Apart(vec![chunks.collect()])
            },
            finish: |item: usize, chunks: BatchChunks| {
                finishes.fetch_add(1, Ordering::SeqCst);
                if item == 5 || item == 7 {
                    let start = std::time::Instant::now();
                    while item == 5 && !later_failed.load(Ordering::SeqCst) {
                        assert!(start.elapsed().as_secs() < 120, "item 7 never came");
                        std::thread::yield_now();
                    }
                    note_first(&unread, item as u32, anyhow::anyhow!("item {item}"));
                    later_failed.store(true, Ordering::SeqCst);
                    return Vec::new();
                }
                let chunks = chunks.into_iter().flatten();
                chunks.flat_map(|chunk| chunk.hits).collect()
            },
            save: |item: usize, hits: Vec<PrelimHit>| {
                let hits = hits.iter().map(|hit| (hit.query_idx, hit.context_idx));
                saved.push((item, hits.collect::<Vec<_>>()));
            },
        };
        pool.install(|| {
            if with_window {
                let search = |_: &mut (), item: usize| Found(item);
                x_bnstream::search_in_order(ITEMS, 64, true, None, &|| (), &search, &mut steps);
            } else {
                x_bnstream::hand_over_all((0..ITEMS).map(Found).collect(), &mut steps);
            }
        });
        let want: Vec<(usize, Vec<(u32, u32)>)> = (0..ITEMS)
            .map(|item| {
                let chunks = match item {
                    5 | 7 | 9 => 0,
                    _ if item % 2 == 1 => 3,
                    _ => 1,
                };
                (
                    item,
                    (0..chunks).map(|chunk| (item as u32, chunk)).collect(),
                )
            })
            .collect();
        assert_eq!(saved, want, "window: {with_window}");
        assert!(settled.iter().copied().eq(0..ITEMS), "settled in order");
        assert_eq!(finishes.load(Ordering::SeqCst), 6, "each finish runs once");
        let (ordinal, error) = first_of(unread).expect("an error");
        assert_eq!((ordinal, error.to_string().as_str()), (5, "item 5"));
    }
}
