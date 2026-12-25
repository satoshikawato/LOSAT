//! Tests of the search without the one-thread history (`diag_spec.rs`): against NCBI's table as
//! the one-thread search keeps it (`DiagHashTable` with the cells of every earlier chunk).
use super::super::{advance_diag_table_offset, diag_hash_insert_window, DiagHashTable};
use super::*;

/// One hit as the scan hands it to the table: its diagonal, its subject offset (chunk
/// coordinates), the end its extension reaches, and whether its word is masked (no insert).
#[derive(Clone, Copy, Debug)]
struct Hit {
    diag: i32,
    s_off: i32,
    end: i32,
    masked: bool,
}

/// NCBI's one-hit decision (`s_BlastnDiagHashExtendInitialHit`, na_ungapped.c:832-944, window 0,
/// word 28) on `h`: `true` when the hit is not rejected. The decision is logged on a table searched
/// without the history.
fn one_hit(h: &mut DiagHashTable, hit: Hit) -> bool {
    let w = diag_hash_insert_window(0, 0, 28);
    assert_eq!(w, -27);
    let s_off_pos = hit.s_off + h.offset;
    let last_hit = h.retrieve(hit.diag).map_or(0, |c| c.0);
    h.note_hit(hit.diag, s_off_pos, last_hit);
    if s_off_pos < last_hit {
        return false;
    }
    if !hit.masked {
        h.insert_plain(hit.diag, hit.end + h.offset, 0, true, s_off_pos, w);
    }
    true
}

fn hit(diag: i32, s_off: i32, end: i32) -> Hit {
    Hit {
        diag,
        s_off,
        end,
        masked: false,
    }
}

/// NCBI's one-thread chain lengths of `h`.
fn lengths_of(h: &DiagHashTable) -> Vec<u32> {
    let mut l = ChainLengths::new(h.window);
    l.take_table(h);
    (0..DIAGHASH_NUM_BUCKETS).map(|b| l.chain_len(b)).collect()
}

fn lengths(l: &ChainLengths) -> Vec<u32> {
    (0..DIAGHASH_NUM_BUCKETS).map(|b| l.chain_len(b)).collect()
}

/// The chunk of three diagonals in one bucket where the chain's order decides: X ends at 1010, A
/// (diagonal e) at 1000, C at 984 takes the cell of A or of X, then D on e at 972 (inside A's
/// extension) and E on X's diagonal at 980 (inside X's).
fn order_case(b: i32) -> Vec<Hit> {
    let (x, e, c) = (b + 512 * 5, b + 512 * 6, b + 512 * 7);
    vec![
        hit(x, 100, 1010),
        hit(e, 900, 1000),
        hit(c, 984, 1100),
        hit(e, 972, 1000),
        hit(x, 980, 1010),
    ]
}

/// NCBI's table after an earlier chunk of 3,000 letters left `cells` cells in the chain of bucket
/// `b`, with the offset moved on as between chunks.
fn table_after(b: i32, cells: i32) -> DiagHashTable {
    let mut h = DiagHashTable::new(0);
    for k in 0..cells {
        assert!(one_hit(&mut h, hit(b + 512 * k, 100 + 10 * k, 2000)));
    }
    let mut dto = 0i32;
    advance_diag_table_offset(&mut dto, 0, 3000, false, &mut [], &mut [], &mut h);
    h
}

#[test]
fn chain_order_case_checked_against_every_history() {
    let b = 7;
    let mut spec = DiagHashTable::new(0);
    spec.offset = 3000;
    spec.begin_spec();
    let got: Vec<bool> = order_case(b)
        .into_iter()
        .map(|h| one_hit(&mut spec, h))
        .collect();
    let history = spec.end_spec();
    // In the order the cells were made, C takes X's cell: D is rejected, E is not.
    assert_eq!(got, [true, true, true, false, true]);
    let bucket = bucket_of(b);
    assert_eq!(history.buckets.len(), 1);
    assert_eq!(
        (
            history.buckets[0].bucket as usize,
            history.buckets[0].made,
            history.buckets[0].reach
        ),
        (bucket, 2, 2)
    );
    for cells in 0..5u32 {
        let mut ncbi = table_after(b, cells as i32);
        let want: Vec<bool> = order_case(b)
            .into_iter()
            .map(|h| one_hit(&mut ncbi, h))
            .collect();
        let mut l = ChainLengths::new(0);
        l.len[bucket] = cells;
        match l.take(&history) {
            Ok(()) => {
                assert_eq!(got, want, "{cells} old cells: decisions");
                assert_eq!(lengths(&l), lengths_of(&ncbi), "{cells} old cells: lengths");
                assert!(cells >= 2, "{cells} old cells: taken");
            }
            Err(Flip) => {
                assert!(cells < 2, "{cells} old cells: flipped");
                assert_ne!(got, want, "{cells} old cells: the decisions differ");
                assert_eq!(l.chain_len(bucket), cells, "{cells} old cells: unchanged");
                // Searched again on the one-thread table: NCBI's decisions and lengths.
                let mut exact = DiagHashTable::new(0);
                exact.offset = ncbi.offset;
                exact.begin_exact(&l);
                let again: Vec<bool> = order_case(b)
                    .into_iter()
                    .map(|h| one_hit(&mut exact, h))
                    .collect();
                assert_eq!(again, want, "{cells} old cells: searched again");
                l.take_table(&exact);
                assert_eq!(
                    lengths(&l),
                    lengths_of(&ncbi),
                    "{cells} old cells: lengths again"
                );
            }
        }
    }
}

/// A run with more operations than the log holds hands over none: its chunk is taken when every
/// bucket's reach is at most its one-thread length, and searched again on the one-thread table when
/// not, also when its decisions would be the same. Both give NCBI's decisions and lengths, and the
/// next chunk of the table is logged again.
#[test]
fn chunk_past_the_log_is_taken_or_searched_again() {
    let b = 7;
    let bucket = bucket_of(b);
    // `order_case` with hits inside its first extension after it, more than the log holds; whole
    // (the chain's order decides its last two hits) and without those two (it decides nothing).
    let past_the_log = |hits: usize| {
        let mut chunk = order_case(b);
        chunk.truncate(hits);
        let inside = hit(b + 512 * 5, 200, 1010);
        chunk.splice(1..1, std::iter::repeat_n(inside, LOG_OPERATIONS));
        chunk
    };
    let mut spec = DiagHashTable::new(0);
    spec.offset = 3000;
    for (hits, order_decides) in [(5, true), (3, false)] {
        let chunk = past_the_log(hits);
        spec.begin_spec();
        let got: Vec<bool> = chunk.iter().map(|&h| one_hit(&mut spec, h)).collect();
        let full = spec.spec.as_ref().unwrap();
        assert_eq!(full.logged, 0, "a run that does not fit leaves the log");
        assert!(full.buckets[bucket].ops.capacity() <= KEPT_CAPACITY);
        let history = spec.end_spec();
        assert_eq!(history.ops.capacity(), 0);
        assert_eq!((history.buckets[0].made, history.buckets[0].reach), (2, 2));
        for cells in 0..5u32 {
            let mut ncbi = table_after(b, cells as i32);
            let want: Vec<bool> = chunk.iter().map(|&h| one_hit(&mut ncbi, h)).collect();
            let mut l = ChainLengths::new(0);
            l.len[bucket] = cells;
            let taken = l.take(&history).is_ok();
            assert_eq!(taken, cells >= 2, "{cells} old cells: taken");
            assert_eq!(got == want, taken || !order_decides, "{cells} old cells");
            if !taken {
                assert_eq!(l.chain_len(bucket), cells, "{cells} old cells: unchanged");
                let mut exact = DiagHashTable::new(0);
                exact.offset = ncbi.offset;
                exact.begin_exact(&l);
                let again: Vec<bool> = chunk.iter().map(|&h| one_hit(&mut exact, h)).collect();
                assert_eq!(again, want, "{cells} old cells: searched again");
                l.take_table(&exact);
            }
            assert_eq!(lengths(&l), lengths_of(&ncbi), "{cells} old cells: lengths");
        }
        // The next chunk of the same table has its log.
        spec.begin_spec();
        for h in order_case(b) {
            one_hit(&mut spec, h);
        }
        let next = spec.end_spec();
        // The run's start, five hits and four inserts.
        assert_eq!(next.ops.len(), 10);
    }
}

/// The log's bound holds for all the chunks of a job together: a chunk that finds no room, and one
/// whose reach an earlier chunk of the job made cells for, hand over their reach without operations;
/// chunks that other tables searched (each a job of its own) and that a job takes over
/// (`append_spec_chunks`) are cut to the same.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn chunks_of_a_job_share_one_log() {
    let long = |b: i32| {
        let mut chunk = order_case(b);
        let inside = hit(b + 512 * 5, 200, 1010);
        chunk.splice(1..1, std::iter::repeat_n(inside, 30_000));
        chunk
    };
    // Bucket 9 finds no room after buckets 7 and 8; bucket 7 finds it, but made its two cells before.
    let chunks = [long(7), long(8), long(9), order_case(7)];
    let mut dto = 0i32;
    let mut search = |h: &mut DiagHashTable, chunk: &[Hit]| {
        for &hit in chunk {
            one_hit(h, hit);
        }
        advance_diag_table_offset(&mut dto, 0, 3000, false, &mut [], &mut [], h);
    };
    let (mut job, mut task, mut owner) = (
        DiagHashTable::new(0),
        DiagHashTable::new(0),
        DiagHashTable::new(0),
    );
    for table in [&mut job, &mut task, &mut owner] {
        table.begin_spec();
    }
    for chunk in &chunks {
        search(&mut job, chunk);
        search(&mut task, chunk);
        let own = task.take_spec_chunks();
        // The run's start, the hits and four inserts.
        assert_eq!(
            own[0].history.ops.len(),
            chunk.len() + 5,
            "a job of one chunk"
        );
        owner.append_spec_chunks(own);
    }
    let ends = job.take_spec_chunks();
    assert_eq!(
        ends,
        owner.take_spec_chunks(),
        "searched here or taken over"
    );
    let handed: Vec<(usize, u32, u32)> = ends
        .iter()
        .map(|end| {
            let b = &end.history.buckets[0];
            (end.history.ops.len(), b.reach, b.bare)
        })
        .collect();
    assert_eq!(
        handed,
        [(30_010, 2, 0), (30_010, 2, 0), (0, 2, 2), (0, 2, 2)]
    );
    // Without old cells the first chunk flips; with them in buckets 7 and 8 the third has nothing to
    // replay; with them in all three every chunk is taken.
    for (old, checked) in [(0, Err(0)), (2, Err(2)), (3, Ok(()))] {
        let mut l = ChainLengths::new(0);
        l.len[7..7 + old].fill(2);
        assert_eq!(l.check(&ends), checked, "old cells in {old} buckets");
    }
    // The next job has the whole log.
    search(&mut job, &chunks[2]);
    assert_eq!(job.take_spec_chunks()[0].history.ops.len(), 30_010);
}

/// `hits` on tables with 0 to 4 old cells in bucket `b`: a chunk's history without them, whether
/// the check takes it for each count, and in every case NCBI's decisions and lengths, by the check or
/// by the search again.
fn against_old_cells(b: i32, hits: &[Hit]) -> (ChunkHistory, Vec<bool>) {
    let bucket = bucket_of(b);
    let mut spec = DiagHashTable::new(0);
    spec.offset = 3000;
    spec.begin_spec();
    let got: Vec<bool> = hits.iter().map(|&h| one_hit(&mut spec, h)).collect();
    let history = spec.end_spec();
    let mut all_taken = Vec::new();
    for cells in 0..5u32 {
        let mut ncbi = table_after(b, cells as i32);
        let want: Vec<bool> = hits.iter().map(|&h| one_hit(&mut ncbi, h)).collect();
        let mut l = ChainLengths::new(0);
        l.len[bucket] = cells;
        let taken = l.take(&history).is_ok();
        if taken {
            assert_eq!(got, want, "{cells} old cells: decisions");
        } else {
            let mut exact = DiagHashTable::new(0);
            exact.offset = ncbi.offset;
            exact.begin_exact(&l);
            let again: Vec<bool> = hits.iter().map(|&h| one_hit(&mut exact, h)).collect();
            assert_eq!(again, want, "{cells} old cells: searched again");
            l.take_table(&exact);
        }
        assert_eq!(lengths(&l), lengths_of(&ncbi), "{cells} old cells: lengths");
        all_taken.push(taken);
    }
    (history, all_taken)
}

/// The runs of a bucket (module doc, item 5): a run whose reach is at most the cells made before it
/// leaves no operation, one that reaches further is kept with them and replayed from as many dead
/// cells, and a hit before a closed run's end takes the log away.
#[test]
fn runs_of_a_bucket_keep_only_what_the_check_needs() {
    let b = 7;
    let at = |hits: Vec<Hit>, start: i32| -> Vec<Hit> {
        let moved = |h: Hit| hit(h.diag, h.s_off + start, h.end + start);
        hits.into_iter().map(moved).collect()
    };
    // The same run three times: the later ones find the cells of the first.
    let repeated = [0, 2000, 4000]
        .map(|start| at(order_case(b), start))
        .concat();
    let (history, taken) = against_old_cells(b, &repeated);
    assert_eq!(history.ops.len(), 10, "the first run");
    assert_eq!((history.buckets[0].made, history.buckets[0].reach), (2, 2));
    assert_eq!(taken, [false, false, true, true, true]);
    // A later run on more diagonals than the first made cells, which the order does not decide.
    let wide: Vec<Hit> = (0..4)
        .map(|k| hit(b + 512 * (10 + k), 100 + k, 1000 + k))
        .chain([hit(b + 512 * 20, 1001, 1100)])
        .collect();
    let two = [order_case(b), at(wide, 2000)].concat();
    let (history, taken) = against_old_cells(b, &two);
    let starts: Vec<Op> = history
        .ops
        .iter()
        .copied()
        .filter(|op| matches!(op, Op::Run { .. }))
        .collect();
    assert_eq!(starts, [Op::Run { cells: 0 }, Op::Run { cells: 2 }]);
    assert_eq!((history.buckets[0].made, history.buckets[0].reach), (4, 4));
    assert_eq!(taken, [false, false, true, true, true]);
    // A scan that steps back into the first run after it was closed.
    let mut back = repeated;
    back.push(hit(b + 512 * 6, 980, 1000));
    let (history, taken) = against_old_cells(b, &back);
    assert_eq!((history.ops.len(), history.buckets[0].reach), (0, u32::MAX));
    assert_eq!(taken, [false; 5]);
}

/// A xorshift64* stream for the chunks below.
struct Rng(u64);

impl Rng {
    fn step(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn below(&mut self, n: u64) -> i32 {
        (self.step() % n) as i32
    }
}

/// A chunk's hits as a scan hands them over: in subject order, each word starting up to 8 letters
/// left of its scan position (a left mini-extension), on few diagonals of two buckets, so that
/// chains hold several stale cells.
fn chunk_hits(rng: &mut Rng, len: i32) -> Vec<Hit> {
    let mut hits = Vec::new();
    let mut pos = 0;
    // Every extension ends inside the chunk (at most 23 + 150 + 67 letters past `pos`).
    while pos < len - 300 {
        pos += rng.below(24);
        if rng.below(16) == 0 {
            // Past every level: the buckets' runs end.
            pos += 150;
        }
        let s_off = (pos - rng.below(9)).max(0);
        let b = if rng.below(2) == 0 { 3 } else { 7 };
        let diag = b + 512 * rng.below(6);
        hits.push(Hit {
            diag,
            s_off,
            end: s_off + 28 + rng.below(40),
            masked: rng.below(10) == 0,
        });
    }
    hits
}

#[test]
fn chunks_checked_in_ordinal_order_give_one_thread_decisions() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut ncbi = DiagHashTable::new(0);
    let mut spec = DiagHashTable::new(0);
    let mut exact = DiagHashTable::new(0);
    let mut l = ChainLengths::new(0);
    let mut dto = 0i32;
    let (mut taken, mut flipped, mut resets) = (0, 0, 0);
    for chunk in 0..400 {
        // Every 20th chunk starts near the limit again (a larger offset leaves the old cells
        // dead), so the chunks after it meet an emptied table, whose short chains flip decisions.
        if chunk % 20 == 0 {
            ncbi.offset = i32::MAX / 4 - 5_000;
            l.offset = ncbi.offset;
        }
        let len = 1000 + rng.below(3000);
        let hits = chunk_hits(&mut rng, len);
        let want: Vec<bool> = hits.iter().map(|&h| one_hit(&mut ncbi, h)).collect();
        spec.offset = ncbi.offset;
        spec.begin_spec();
        let got: Vec<bool> = hits.iter().map(|&h| one_hit(&mut spec, h)).collect();
        let history = spec.end_spec();
        match l.take(&history) {
            Ok(()) => {
                taken += 1;
                assert_eq!(got, want, "chunk taken: decisions");
            }
            Err(Flip) => {
                flipped += 1;
                exact.offset = ncbi.offset;
                exact.begin_exact(&l);
                let again: Vec<bool> = hits.iter().map(|&h| one_hit(&mut exact, h)).collect();
                assert_eq!(again, want, "chunk searched again: decisions");
                l.take_table(&exact);
            }
        }
        assert_eq!(lengths(&l), lengths_of(&ncbi), "lengths after the chunk");
        let before = ncbi.offset;
        advance_diag_table_offset(
            &mut dto,
            0,
            len as usize,
            false,
            &mut [],
            &mut [],
            &mut ncbi,
        );
        l.end_chunk(len as usize);
        if ncbi.offset < before {
            resets += 1;
        }
        assert_eq!(
            lengths(&l),
            lengths_of(&ncbi),
            "lengths after the offset moved"
        );
    }
    eprintln!("taken {taken}, searched again {flipped}, tables emptied {resets}");
    assert!(taken > 0 && flipped > 0 && resets > 0);
}

// Sequences of one to three chunks, each searched without the history on a worker's table whose
// chunk ends are those of the search (`advance_diag_table_offset`), handed over in ordinal order
// (`take_spec_chunks`, `OrdinalCheck::check`); a sequence with a chunk whose decisions differ is
// searched again from its start on the one-thread table (`OrdinalCheck::begin_again`, then
// `searched_again`). Every decision and the lengths and offset after each sequence are those of
// NCBI's one table, and the chunks count the worker's extensions (one per insert).
#[test]
fn sequences_handed_over_in_ordinal_order_give_one_thread_decisions() {
    let mut rng = Rng(0x2545_F491_4F6C_DD1D);
    let mut ncbi = DiagHashTable::new(0);
    let mut worker = DiagHashTable::new(0);
    let mut exact = DiagHashTable::new(0);
    let mut check = OrdinalCheck::new(0);
    check.lengths = ChainLengths::of_table(&ncbi);
    worker.begin_spec();
    let (mut dto, mut taken, mut again, mut resets, mut later_flips) = (0i32, 0, 0, 0, 0);
    for sequence in 0..400 {
        // As in the test above: the sequences after every 10th meet an emptied table.
        if sequence % 10 == 0 {
            ncbi.offset = i32::MAX / 4 - 5_000;
            check.lengths.offset = ncbi.offset;
        }
        let chunks: Vec<(i32, Vec<Hit>)> = (0..1 + rng.below(3))
            .map(|_| {
                let len = 1000 + rng.below(3000);
                (len, chunk_hits(&mut rng, len))
            })
            .collect();
        let mut want = Vec::new();
        for (len, hits) in &chunks {
            want.push(
                hits.iter()
                    .map(|&h| one_hit(&mut ncbi, h))
                    .collect::<Vec<bool>>(),
            );
            let before = ncbi.offset;
            advance_diag_table_offset(
                &mut dto,
                0,
                *len as usize,
                false,
                &mut [],
                &mut [],
                &mut ncbi,
            );
            if ncbi.offset < before {
                resets += 1;
            }
        }
        let mut got = Vec::new();
        let mut inserts = 0u64;
        for (len, hits) in &chunks {
            got.push(
                hits.iter()
                    .map(|&h| one_hit(&mut worker, h))
                    .collect::<Vec<bool>>(),
            );
            inserts += hits
                .iter()
                .zip(got.last().unwrap())
                .filter(|&(h, kept)| *kept && !h.masked)
                .count() as u64;
            advance_diag_table_offset(
                &mut dto,
                0,
                *len as usize,
                false,
                &mut [],
                &mut [],
                &mut worker,
            );
        }
        let ends = worker.take_spec_chunks();
        assert_eq!(ends.len(), chunks.len(), "one end per chunk");
        let expected = ChunkCounts {
            extended: inserts,
            ..ChunkCounts::default()
        };
        assert_eq!(chunk_counts(&ends), expected, "the worker's extensions");
        let start = check.lengths.clone();
        if check.check(&ends) {
            taken += 1;
            assert_eq!(got, want, "sequence taken: decisions");
        } else {
            again += 1;
            // A refused sequence leaves the lengths at its start, also when a later chunk flips.
            assert_eq!(
                lengths(&check.lengths),
                lengths(&start),
                "lengths at the start"
            );
            assert_eq!(check.lengths.offset, start.offset, "offset at the start");
            if start.clone().check(&ends[..1]).is_ok() {
                later_flips += 1;
            }
            check.begin_again(&mut exact);
            for ((len, hits), want) in chunks.iter().zip(&want) {
                let decisions: Vec<bool> = hits.iter().map(|&h| one_hit(&mut exact, h)).collect();
                assert_eq!(&decisions, want, "sequence searched again: decisions");
                advance_diag_table_offset(
                    &mut dto,
                    0,
                    *len as usize,
                    false,
                    &mut [],
                    &mut [],
                    &mut exact,
                );
            }
            check.searched_again(&exact);
        }
        assert_eq!(
            lengths(&check.lengths),
            lengths_of(&ncbi),
            "lengths after the sequence"
        );
        assert_eq!(
            check.lengths.offset, ncbi.offset,
            "offset after the sequence"
        );
    }
    eprintln!(
        "taken {taken}, searched again {again} ({later_flips} at a later chunk), tables emptied {resets}"
    );
    assert!(taken > 0 && again > 0 && resets > 0);
}
