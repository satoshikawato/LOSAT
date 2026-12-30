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
    /// Rejected by LOSAT_X_BNSEEDBOUND: inserted, but its extension did not run (and counts none).
    bounded: bool,
}

/// What the table decided about a hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Decision {
    Rejected,
    /// Not rejected, and its word is masked: nothing is written.
    Masked,
    Inserted,
}

/// Which hits were inserted. Whether a masked hit is rejected changes no result, so a first search
/// that stands may differ there; the second scan compares it too, and can ask for a search again
/// that only such a hit differs in.
fn inserted(decisions: &[Vec<Decision>]) -> Vec<Vec<bool>> {
    let of = |chunk: &Vec<Decision>| chunk.iter().map(|&d| d == Decision::Inserted).collect();
    decisions.iter().map(of).collect()
}

/// NCBI's one-hit decision (`s_BlastnDiagHashExtendInitialHit`, na_ungapped.c:832-944, window 0,
/// word 28) on `h`.
fn one_hit(h: &mut DiagHashTable, hit: Hit) -> Decision {
    let w = diag_hash_insert_window(0, 0, 28);
    assert_eq!(w, -27);
    let s_off_pos = hit.s_off + h.offset;
    let last_hit = h.retrieve(hit.diag).map_or(0, |c| c.0);
    let last_hit = h.decided::<false>(h.is_verify(), hit.diag, s_off_pos, last_hit);
    if s_off_pos < last_hit {
        return Decision::Rejected;
    }
    if hit.masked {
        return Decision::Masked;
    }
    if !hit.bounded {
        h.note_extended();
    }
    h.insert_plain(hit.diag, hit.end + h.offset, 0, true, s_off_pos, w);
    Decision::Inserted
}

fn hit(diag: i32, s_off: i32, end: i32) -> Hit {
    Hit {
        diag,
        s_off,
        end,
        masked: false,
        bounded: false,
    }
}

/// NCBI's one-thread chain lengths of `h`, as `lengths` gives them.
fn lengths_of(h: &DiagHashTable) -> Vec<u32> {
    let mut l = ChainLengths::new(h.window);
    l.take_table(h);
    lengths(&l)
}

/// The history in `l`: a length of 0 is one of 1 (module doc, item 3).
fn lengths(l: &ChainLengths) -> Vec<u32> {
    l.len.iter().map(|&len| len.max(1)).collect()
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
        let made = one_hit(&mut h, hit(b + 512 * k, 100 + 10 * k, 2000));
        assert_eq!(made, Decision::Inserted);
    }
    let mut dto = 0i32;
    advance_diag_table_offset(&mut dto, 0, 3000, false, &mut [], &mut [], &mut h);
    h
}

/// A chunk: its length and its hits in the order of the scan.
type Chunk = (i32, Vec<Hit>);

/// The search of a sequence on `h`: every chunk's decisions, and its end. In the second scan a
/// chunk may be passed over, and only the lookup hits in question are handed to the table, as
/// `prelim_chunk_hits` and `extend_offset_pairs` do; the others are rejected there. `passed_over`
/// counts those chunks.
fn search(h: &mut DiagHashTable, chunks: &[Chunk], passed_over: &mut usize) -> Vec<Vec<Decision>> {
    let mut dto = 0i32;
    let mut decisions = Vec::new();
    for (len, hits) in chunks {
        if h.skips_scan() {
            *passed_over += 1;
        } else if h.is_verify() {
            // (An offset below 0 wraps; the pair's diagonal is the hit's again.)
            let pair = |hit: &Hit| OffsetPair {
                q_off: (hit.s_off - hit.diag) as isize as usize,
                s_off: hit.s_off as usize,
                s_range: 0,
            };
            let pairs: Vec<OffsetPair> = hits.iter().map(pair).collect();
            let (asked, n) = h.pairs_in_question(&pairs).expect("a second scan");
            let followed = |h: &mut DiagHashTable, hit: &Hit| {
                h.pairs_in_question(&[pair(hit)])
                    .is_some_and(|(_, n)| n == 1)
            };
            let looked_at: Vec<&Hit> = hits.iter().filter(|hit| followed(h, hit)).collect();
            assert_eq!(n, looked_at.len());
            for (got, hit) in asked[..n].iter().zip(looked_at) {
                let want = pair(hit);
                assert_eq!((got.q_off, got.s_off), (want.q_off, want.s_off));
            }
            h.keep_buffer(asked);
            for &hit in hits {
                let looked_at = followed(h, &hit);
                let decision = one_hit(h, hit);
                assert!(
                    decision == Decision::Rejected || looked_at,
                    "a hit outside is rejected"
                );
            }
        } else {
            assert!(h.pairs_in_question(&[]).is_none(), "every pair is searched");
            decisions.push(hits.iter().map(|&hit| one_hit(h, hit)).collect());
        }
        let len = *len as usize;
        advance_diag_table_offset(&mut dto, 0, len, false, &mut [], &mut [], h);
    }
    decisions
}

/// The chunks that `found` hands over.
fn chunks_in(found: &Packed) -> usize {
    let mut left = found.chunks();
    std::iter::from_fn(|| next_chunk(&mut left)).count()
}

/// How a sequence was settled at its hand-over: every reach was at most its length, the second scan
/// found the one-thread decisions, or it did not and the sequence was searched again.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Settled {
    Passed,
    SecondScan,
    Again,
}

/// The hand-over of `chunks`, for which a worker made the decisions `got` and NCBI's table `want`
/// (`ncbi` is that table after them): what stands are NCBI's decisions, with its lengths and offset
/// after them, and the counters keep one search. A sequence is searched again only when its first
/// search made another decision (a masked hit's included).
fn settle(
    check: &mut OrdinalCheck,
    found: HandOver,
    chunks: &[Chunk],
    (got, want): (&[Vec<Decision>], &[Vec<Decision>]),
    ncbi: &DiagHashTable,
    passed_over: &mut usize,
) -> Settled {
    let first_search = match &found {
        HandOver::Searched(found) => found.counts(),
        _ => ChunkCounts::default(),
    };
    let mut table = DiagHashTable::new(0);
    let taken_back = std::cell::RefCell::new(Vec::new());
    let settled = match check.accepts(found) {
        Ok(()) => Settled::Passed,
        Err(found) => {
            let Ok(again) = check.search_again(
                found,
                &mut table,
                |table| table,
                |counts| taken_back.borrow_mut().push(counts),
                |table| Ok::<_, std::convert::Infallible>(search(table, chunks, passed_over)),
            );
            match again {
                None => Settled::SecondScan,
                Some(again) => {
                    assert_eq!(again, want, "searched again: decisions");
                    Settled::Again
                }
            }
        }
    };
    match settled {
        Settled::Again => assert_ne!(got, want, "searched again for nothing"),
        _ => assert_eq!(inserted(got), inserted(want), "{settled:?}"),
    }
    let taken_back = taken_back.into_inner();
    match settled {
        Settled::Passed => assert!(taken_back.is_empty()),
        Settled::SecondScan => {
            assert_eq!(taken_back.len(), 1);
            assert!(taken_back[0].extended <= first_search.extended);
        }
        Settled::Again => assert_eq!(taken_back[1..], [first_search]),
    }
    assert_eq!(lengths(&check.lengths), lengths_of(ncbi), "{settled:?}");
    assert_eq!(check.lengths.offset, ncbi.offset, "{settled:?}");
    settled
}

/// `hits` as a chunk of 8,000 letters on tables with 0 to 4 old cells in bucket `b`: the bucket's
/// record of the first search (cells made, reach), and how each count settles it (one old cell the
/// same way when the check has none).
fn against_old_cells(b: i32, hits: &[Hit]) -> ((u32, u32), Vec<Settled>) {
    let chunks = [(8000, hits.to_vec())];
    let mut record = (0, 0);
    let mut settled: Vec<Settled> = [(0, 0), (1, 0), (1, 1), (2, 2), (3, 3), (4, 4)]
        .map(|(cells, len)| {
            let mut worker = DiagHashTable::new(0);
            worker.begin_spec();
            let got = search(&mut worker, &chunks, &mut 0);
            let found = worker.hand_over(false);
            let HandOver::Searched(searched) = &found else {
                panic!("a table without the history hands over chunks");
            };
            let buckets = histories(searched.chunks());
            let [history] = buckets[..] else {
                panic!("one bucket");
            };
            assert_eq!(history.bucket as usize, bucket_of(b));
            record = (history.made, history.reach);
            let mut ncbi = table_after(b, cells);
            let mut check = OrdinalCheck::new(0);
            check.lengths = ChainLengths::of_table(&ncbi);
            assert_eq!(check.lengths.of(bucket_of(b) as u16), cells as u32);
            check.lengths.len[bucket_of(b)] = len;
            let want = search(&mut ncbi, &chunks, &mut 0);
            settle(&mut check, found, &chunks, (&got, &want), &ncbi, &mut 0)
        })
        .into();
    assert_eq!(settled.remove(1), settled[1]);
    (record, settled)
}

/// The chain's order decides the last two hits of `order_case`: with fewer old cells than its reach
/// it is searched again. Without those two hits the order decides nothing, and the second scan
/// finds that out.
#[test]
fn chain_order_case_checked_against_every_history() {
    use Settled::{Again, Passed, SecondScan};
    let b = 7;
    let mut hits = order_case(b);
    let mut spec = DiagHashTable::new(0);
    spec.begin_spec();
    // In the order the cells were made, C takes X's cell: D is rejected, E is not.
    let got = search(&mut spec, &[(8000, hits.clone())], &mut 0);
    assert_eq!(inserted(&got), [[true, true, true, false, true]]);
    let (record, settled) = against_old_cells(b, &hits);
    assert_eq!(record, (2, 2));
    assert_eq!(settled, [Again, Again, Passed, Passed, Passed]);
    hits.truncate(3);
    let (record, settled) = against_old_cells(b, &hits);
    assert_eq!(record, (2, 2));
    assert_eq!(settled, [SecondScan, SecondScan, Passed, Passed, Passed]);
}

/// The runs of a bucket (module doc, item 5): a run whose reach is at most the cells made before it
/// does not count, one that reaches further does, and a hit before a closed run's end gives the
/// largest reach, which only the second scan can settle.
#[test]
fn runs_of_a_bucket_count_only_past_the_cells_before_them() {
    use Settled::{Again, Passed, SecondScan};
    let b = 7;
    let at = |hits: Vec<Hit>, start: i32| -> Vec<Hit> {
        let moved = |h: Hit| hit(h.diag, h.s_off + start, h.end + start);
        hits.into_iter().map(moved).collect()
    };
    // The same run three times: the later ones find the cells of the first.
    let repeated = [0, 2000, 4000]
        .map(|start| at(order_case(b), start))
        .concat();
    let (record, settled) = against_old_cells(b, &repeated);
    assert_eq!(record, (2, 2));
    assert_eq!(settled, [Again, Again, Passed, Passed, Passed]);
    // A later run on more diagonals than the first made cells, which the order does not decide.
    let wide: Vec<Hit> = (0..4)
        .map(|k| hit(b + 512 * (10 + k), 100 + k, 1000 + k))
        .chain([hit(b + 512 * 20, 1001, 1100)])
        .collect();
    let two = [order_case(b), at(wide, 2000)].concat();
    let (record, settled) = against_old_cells(b, &two);
    assert_eq!(record, (4, 4));
    assert_eq!(settled, [Again, Again, SecondScan, SecondScan, Passed]);
    // A scan that steps back into the first run after it was closed: a hit that the last run's cell
    // rejects.
    let mut back = repeated.clone();
    back.push(hit(b + 512 * 7, 984, 1100));
    let (record, settled) = against_old_cells(b, &back);
    assert_eq!(record, (2, u32::MAX));
    assert_eq!(settled, [Again, Again, SecondScan, SecondScan, SecondScan]);
    // And one that inserts (no cell is writable there, so it makes a third one).
    let mut back = repeated;
    back.push(hit(b + 512 * 6, 980, 1000));
    let (record, settled) = against_old_cells(b, &back);
    assert_eq!(record, (3, u32::MAX));
    assert_eq!(settled, [Again, Again, SecondScan, SecondScan, SecondScan]);
}

/// A run ends past the levels of all its cells, the first one's too, which was written before the
/// bucket had a state; the cells made before it do not count in the runs after it.
#[test]
fn runs_end_past_every_level_of_a_bucket() {
    use Settled::{Passed, SecondScan};
    let of = |hits: [(i32, i32); 4]| -> Vec<Hit> {
        let diags = (3..).map(|k| 7 + 512 * k);
        diags.zip(hits).map(|(d, h)| hit(d, h.0, h.1)).collect()
    };
    // The third hit is past one of the two cells, the last one is less than a word past both.
    for ends in [[1000, 3000], [3000, 2000]] {
        let hits = of([(100, ends[0]), (200, ends[1]), (2100, 2990), (3010, 3100)]);
        let (record, settled) = against_old_cells(7, &hits);
        assert_eq!(record, (2, 2));
        assert_eq!(settled, [SecondScan, SecondScan, Passed, Passed, Passed]);
    }
    // The third hit ends the run, and the last one could take its cell or the second one's.
    let hits = of([(100, 1000), (200, 1000), (2000, 2010), (2020, 2030)]);
    let (record, settled) = against_old_cells(7, &hits);
    assert_eq!(record, (2, 0));
    assert_eq!(settled, [Passed; 5]);
}

/// What `chunks` (`Packed::chunks`) say of each bucket, chunk after chunk.
fn histories(mut chunks: &[u32]) -> Vec<BucketHistory> {
    std::iter::from_fn(|| next_chunk(&mut chunks))
        .flat_map(|chunk| chunk.histories().collect::<Vec<_>>())
        .collect()
}

/// A history comes back as it was put in, on both sides of the largest numbers that a word has room
/// for; one that fits takes one word.
#[test]
fn chunk_words_keep_every_history() {
    let (made, reach) = (1 << MADE_BITS, WIDE);
    let mut all = Vec::new();
    let mut words = vec![9 | HISTORIES, 0];
    for bucket in [0, 1, 300, DIAGHASH_NUM_BUCKETS as u16 - 1] {
        for made in [0, 1, made - 1, made, u32::MAX] {
            for reach in [0, 1, reach - 1, reach, reach + 1, u32::MAX] {
                let history = BucketHistory {
                    bucket,
                    made,
                    reach,
                };
                let before = words.len();
                push_history(&mut words, history);
                let fits = made < 1 << MADE_BITS && reach < WIDE;
                assert_eq!(words.len() - before, if fits { 1 } else { 3 });
                all.push(history);
            }
        }
    }
    words[1] = words.len() as u32 - 2;
    // (The next chunk's word is not this one's.)
    words.push(7);
    let mut left = &words[..];
    let chunk = next_chunk(&mut left).expect("a chunk");
    assert_eq!(chunk.len, 9);
    assert!(chunk.histories().eq(all));
    assert_eq!(left, [7]);
    let quiet = next_chunk(&mut left).expect("a chunk of one word");
    assert_eq!(quiet.len, 7);
    assert!(quiet.histories().next().is_none() && left.is_empty());
    assert!(next_chunk(&mut left).is_none());
}

/// The diagonal of bucket `bucket` that is the `k`-th one of it from 0 on.
fn diag_in(bucket: usize, k: usize) -> i32 {
    let mut diags = (0..).filter(|&diag| bucket_of(diag) == bucket);
    diags.nth(k).expect("a diagonal of each bucket")
}

/// A worker's chunk that makes one cell in some buckets and three in another hands over the other one
/// alone, and one that makes one cell in each hands its length over; the lengths after the check are
/// those of NCBI's table.
#[test]
fn buckets_with_one_cell_are_not_handed_over() {
    let buckets = [0, 1, 31, 32, 63, 64, 300, DIAGHASH_NUM_BUCKETS - 1];
    let ones = buckets.map(|b| hit(diag_in(b, 0), 200, 300));
    // Bucket 69: three live cells, then a hit past the first two.
    let ends = [1000, 1000, 1100, 2000];
    let three = [0, 1, 2, 3].map(|k| hit(diag_in(69, k), 100 + 950 * i32::from(k == 3), ends[k]));
    let mut worker = DiagHashTable::new(0);
    let mut searched = |hits: Vec<Hit>| {
        worker.begin_spec();
        search(&mut worker, &[(5000, hits)], &mut 0);
        let HandOver::Searched(found) = worker.hand_over(false) else {
            panic!("a sequence with an extension");
        };
        found
    };
    assert_eq!(searched(ones.to_vec()).chunks(), [5000]);
    let found = searched([&three[..], &ones].concat());
    assert_eq!(found.chunks().len(), 3);
    let history = BucketHistory {
        bucket: 69,
        made: 3,
        reach: 2,
    };
    assert_eq!(histories(found.chunks()), [history]);
    let words = next_chunk(&mut found.chunks()).expect("a chunk");
    let mut check = ChainLengths::new(0);
    assert!(!check.take(&words), "a reach of 2 on an empty chain");
    assert_eq!(check.len, [0; DIAGHASH_NUM_BUCKETS], "unchanged");
    let mut want = [0; DIAGHASH_NUM_BUCKETS];
    for len in [2, 3, 7] {
        check.len[69] = len;
        want[69] = len.max(3);
        assert!(check.take(&words));
        assert_eq!(check.len, want);
    }
    // An emptied table forgets them (blast_extend.c:174-179).
    check.offset = i32::MAX;
    check.end_chunk(9);
    assert_eq!(check.len, [0; DIAGHASH_NUM_BUCKETS]);
}

/// A second scan that meets other chunks than the first search handed over does not stand.
#[test]
fn second_scan_of_other_chunks_is_refused() {
    let mut hits = order_case(7);
    hits.truncate(3);
    let chunk = |len: i32| (len, hits.clone());
    let mut worker = DiagHashTable::new(0);
    for (scanned, stands) in [
        (vec![chunk(3000), chunk(2000)], true),
        (vec![chunk(3000)], false),
        (vec![chunk(3000), chunk(2001)], false),
        (vec![chunk(3000), chunk(2000), chunk(2000)], false),
    ] {
        worker.begin_spec();
        search(&mut worker, &[chunk(3000), chunk(2000)], &mut 0);
        let HandOver::Searched(found) = worker.hand_over(false) else {
            panic!("a table without the history hands over chunks");
        };
        let mut table = DiagHashTable::new(0);
        table.begin_verify(ChainLengths::new(0), found);
        search(&mut table, &scanned, &mut 0);
        let (after, counts) = table.end_verify();
        assert_eq!(after.is_some(), stands);
        // The first chunk is followed; the bucket has its cells then, and the second is not.
        assert_eq!(counts.extended, 3);
    }
}

/// What waits for the hand-over comes back whole, and the worker's buffer is empty for the next
/// sequence.
#[test]
fn a_packed_sequence_comes_back_whole() {
    let whole = Searched {
        words: vec![3, HISTORIES | 6, 1, 5, 4_999_999, HISTORIES | 12, 2, 7, 8],
        start: 4,
        asks: true,
        counts: ChunkCounts {
            extended: (1 << 32) + 1,
            saved: 2 << 33,
            scans: 3,
            gapped: u64::MAX,
        },
    };
    let quiet = Searched {
        words: vec![9, 30],
        start: 1,
        ..Searched::default()
    };
    // One chunk, whose extension a search again takes back.
    let extended = Searched {
        words: vec![9],
        counts: ChunkCounts {
            extended: 1,
            ..ChunkCounts::default()
        },
        ..Searched::default()
    };
    for mut found in [whole, quiet, extended] {
        let want = found.clone();
        let HandOver::Searched(packed) = found.hand_over() else {
            panic!("a sequence and the ones before it");
        };
        assert_eq!(packed.parts(), want.words.split_at(want.start));
        assert_eq!(packed.counts(), want.counts);
        assert_eq!(found, Searched::default());
    }
}

/// What the first search of `chunks`, which made the decisions `got`, adds to the counters.
fn counts_of(chunks: &[Chunk], got: &[Vec<Decision>]) -> ChunkCounts {
    let extended = |(hits, got): (&Vec<Hit>, &Vec<Decision>)| {
        let kept = |(hit, d): &(&Hit, &Decision)| **d == Decision::Inserted && !hit.bounded;
        hits.iter().zip(got).filter(kept).count() as u64
    };
    ChunkCounts {
        extended: chunks
            .iter()
            .map(|(_, hits)| hits)
            .zip(got)
            .map(extended)
            .sum(),
        ..ChunkCounts::default()
    }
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
/// chains hold several stale cells. With `steps_back` the scan returns once to an earlier place, as
/// over soft masks stored out of order.
fn chunk_hits(rng: &mut Rng, len: i32, mut steps_back: bool) -> Vec<Hit> {
    let mut hits = Vec::new();
    let mut pos = 0;
    // Every extension ends inside the chunk (at most 23 + 150 + 67 letters past `pos`).
    while pos < len - 300 {
        pos += rng.below(24);
        if steps_back && pos > len / 2 {
            pos -= 400;
            steps_back = false;
        }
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
            bounded: hits.len() % 5 == 0,
        });
    }
    hits
}

// Passes over sequences of one to three chunks: the first sequence of a pass is searched on the
// one-thread table, the others without the history on a worker's table, and all are handed over in
// ordinal order. Every decision that stands, and the lengths and the offset after each sequence, are
// those of NCBI's one table (`settle`).
#[test]
fn sequences_handed_over_in_ordinal_order_give_one_thread_decisions() {
    let mut rng = Rng(0x2545_F491_4F6C_DD1D);
    let (mut passed, mut second_scans, mut again) = (0, 0, 0);
    let (mut resets, mut passed_over, mut later_differences) = (0, 0, 0);
    let (mut stepped_stand, mut stepped_again, mut long_second_scans) = (0, 0, 0);
    let mut worker = DiagHashTable::new(0);
    for _pass in 0..20 {
        let mut ncbi = DiagHashTable::new(0);
        let mut check = OrdinalCheck::new(0);
        worker.begin_spec();
        for sequence in 0..40 {
            // The sequences after every 10th meet an emptied table (a larger offset leaves the old
            // cells dead), whose short chains let the order decide.
            if sequence % 10 == 5 {
                ncbi.offset = i32::MAX / 4 - 5_000;
                check.lengths.offset = ncbi.offset;
            }
            let chunks: Vec<Chunk> = (0..1 + rng.below(3))
                .map(|_| {
                    let len = 1000 + rng.below(3000);
                    let steps_back = rng.below(8) == 0;
                    (len, chunk_hits(&mut rng, len, steps_back))
                })
                .collect();
            let before = ncbi.offset;
            let want = search(&mut ncbi, &chunks, &mut 0);
            resets += usize::from(ncbi.offset < before);
            let known = sequence == 0 && worker.begin_first();
            assert_eq!(known, sequence == 0);
            let got = search(&mut worker, &chunks, &mut 0);
            let found = worker.hand_over(known);
            assert!(worker.spec.is_some(), "the next sequence has no history");
            let stepped = match &found {
                HandOver::After(_) => {
                    assert!(known);
                    assert_eq!(got, want, "the first sequence: decisions");
                    false
                }
                HandOver::Searched(searched) => {
                    assert!(!known);
                    assert_eq!(chunks_in(searched), chunks.len(), "one record per chunk");
                    let expected = counts_of(&chunks, &got);
                    assert_eq!(searched.counts(), expected, "the worker's extensions");
                    histories(searched.chunks())
                        .iter()
                        .any(|b| b.reach == u32::MAX)
                }
                HandOver::Nothing | HandOver::Later | HandOver::Quiet { .. } => {
                    panic!("a sequence has hits")
                }
            };
            let decisions = (&got[..], &want[..]);
            match settle(
                &mut check,
                found,
                &chunks,
                decisions,
                &ncbi,
                &mut passed_over,
            ) {
                Settled::Passed => {
                    passed += usize::from(!known);
                    assert!(!stepped, "no length passes a scan that stepped back");
                }
                Settled::SecondScan => {
                    second_scans += 1;
                    stepped_stand += usize::from(stepped);
                    long_second_scans += usize::from(chunks.len() > 1);
                }
                Settled::Again => {
                    again += 1;
                    stepped_again += usize::from(stepped);
                    later_differences += usize::from(got[0] == want[0]);
                }
            }
        }
    }
    eprintln!(
        "passed {passed}, second scan {second_scans} ({long_second_scans} of several chunks, \
         {stepped_stand} stepped back, {passed_over} chunks passed over), searched again {again} \
         ({later_differences} at a later chunk, {stepped_again} stepped back), emptied {resets}"
    );
    for reached in [
        passed,
        second_scans,
        long_second_scans,
        stepped_stand,
        passed_over,
        again,
        later_differences,
        stepped_again,
        resets,
    ] {
        assert!(reached > 0);
    }
}

/// A chunk that no hit of a scan reaches: no hit, or masked ones only. With `far` it is long enough
/// for a few of them to take the offset past a quarter of the largest 4-byte integer.
fn quiet_chunk(rng: &mut Rng, far: bool) -> Chunk {
    let len = 1000 + rng.below(3000);
    let mut hits = Vec::new();
    if rng.below(2) == 0 {
        hits = chunk_hits(rng, len, false);
        hits.iter_mut().for_each(|hit| hit.masked = true);
    }
    (if far { 200_000_000 } else { len }, hits)
}

// The blocks of a database on two workers, both searched before either is handed over, as the
// stage does (`subject_passes.rs`, `DbSequence`): a sequence that passes with any lengths (without a
// hit, or with every reach 0) hands nothing over, and its chunks come with the next record of its
// block or with the end of the block. The offset passes a quarter of the largest 4-byte integer
// inside such runs too. What stands are the decisions, lengths and offset of NCBI's one table.
#[test]
fn blocks_with_sequences_that_pass_give_one_thread_decisions() {
    let mut rng = Rng(0xA076_1D64_78BD_642F);
    let (mut after_a_run, mut only_a_run, mut resets_in_a_run) = (0, 0, 0);
    let (mut later, mut hits_in_a_run, mut again) = (0, 0, 0);
    for _pass in 0..20 {
        let handed_over = Arc::new(HandedOver::new(0));
        let mut workers = [DiagHashTable::new(0), DiagHashTable::new(0)];
        workers
            .iter_mut()
            .for_each(|worker| worker.begin_worker(&handed_over));
        let mut ncbi = DiagHashTable::new(0);
        let mut ordinal = 0;
        while ordinal < 40 {
            let first = ordinal;
            let mut searched = Vec::new();
            let mut kept = Vec::new();
            for worker in &mut workers {
                for _ in 0..1 + rng.below(6) {
                    let (quiet, few) = (rng.below(2) == 0, rng.below(2) == 0);
                    let chunks: Vec<Chunk> = (0..1 + rng.below(3))
                        .map(|_| {
                            if quiet || rng.below(4) == 0 {
                                let far = rng.below(8) == 0;
                                quiet_chunk(&mut rng, far)
                            } else {
                                let len = 1000 + rng.below(3000);
                                let mut hits = chunk_hits(&mut rng, len, false);
                                hits.truncate(if few { 4 } else { hits.len() });
                                (len, hits)
                            }
                        })
                        .collect();
                    let got = search(worker, &chunks, &mut 0);
                    // An index can give a sequence HSPs that no hit of a scan gave.
                    let has_hsp = rng.below(8) == 0;
                    let found = worker.hand_over_kept(false, has_hsp);
                    if quiet {
                        assert_eq!(found.is_some(), has_hsp);
                    }
                    match found {
                        Some(HandOver::Later) | None => {
                            assert_eq!(found.is_some(), has_hsp);
                            later += usize::from(has_hsp);
                            #[cfg(all(
                                feature = "parallel",
                                any(not(target_arch = "wasm32"), feature = "wasm-threads")
                            ))]
                            assert!(worker.take_over(ordinal + 1).is_none(), "not the next one");
                        }
                        Some(HandOver::Searched(found)) => {
                            let own = counts_of(&chunks, &got);
                            assert_eq!(found.counts(), own, "not those of the ones before it");
                            kept.push((ordinal, HandOver::Searched(found)));
                        }
                        Some(found) => panic!("a sequence that asks: {found:?}"),
                    }
                    searched.push((chunks, got));
                    ordinal += 1;
                }
                if let Some(found) = worker.end_of_block() {
                    only_a_run += 1;
                    kept.push((ordinal - 1, found));
                }
                assert!(worker.end_of_block().is_none(), "nothing waits any more");
            }
            let mut next = first;
            for (ordinal, found) in kept {
                after_a_run += usize::from(next < ordinal);
                for (chunks, got) in &searched[next - first..ordinal - first] {
                    let before = ncbi.offset;
                    let want = search(&mut ncbi, chunks, &mut 0);
                    let made = inserted(got);
                    assert_eq!(made, inserted(&want), "a sequence that passes");
                    hits_in_a_run += usize::from(made.iter().flatten().any(|&made| made));
                    resets_in_a_run += usize::from(ncbi.offset < before);
                }
                let (chunks, got) = &searched[ordinal - first];
                let want = search(&mut ncbi, chunks, &mut 0);
                let check = &mut *handed_over.check();
                let settled = settle(check, found, chunks, (got, &want), &ncbi, &mut 0);
                again += usize::from(settled == Settled::Again);
                handed_over.done(ordinal);
                next = ordinal + 1;
            }
            assert_eq!(next, ordinal, "every sequence was handed over");
        }
    }
    eprintln!(
        "records after a run {after_a_run}, blocks that end with one {only_a_run}, emptied in one \
         {resets_in_a_run}, kept in one {later}, with a hit in one {hits_in_a_run}, searched \
         again {again}"
    );
    for reached in [
        after_a_run,
        only_a_run,
        resets_in_a_run,
        later,
        hits_in_a_run,
        again,
    ] {
        assert!(reached > 0);
    }
}

// A pass in segments (`x_few_subj.rs` `segments`): runs of sequences on two workers' tables, and
// sequences that are searched alone, each on a table of its own. The first sequence of every
// segment is searched on the one-thread table, made from the lengths handed over by then
// (`begin_first`): its decisions are NCBI's, and so are the lengths and the offset after it, from
// which the checks of the next segment go on.
#[test]
fn segments_go_on_from_the_lengths_handed_over() {
    let mut rng = Rng(0xD1B5_4A32_D192_ED03);
    let (mut alone, mut with_history, mut again, mut stand) = (0, 0, 0, 0);
    for _pass in 0..20 {
        let handed_over = Arc::new(HandedOver::new(0));
        let new_table = || {
            let mut table = DiagHashTable::new(0);
            table.begin_worker(&handed_over);
            table
        };
        let mut ncbi = DiagHashTable::new(0);
        let mut ordinal = 0;
        while ordinal < 40 {
            // Near the offset at which the table is emptied (only a larger offset leaves the old
            // cells dead).
            if rng.below(6) == 0 && ncbi.offset < i32::MAX / 4 - 5_000 {
                ncbi.offset = i32::MAX / 4 - 5_000;
                handed_over.check().lengths.offset = ncbi.offset;
            }
            let (is_alone, first) = (rng.below(3) == 0, ordinal);
            let sequences = if is_alone { 1 } else { 1 + rng.below(6) };
            let mut workers = [new_table(), new_table()];
            let mut searched = Vec::new();
            for _ in 0..sequences {
                let chunks: Vec<Chunk> = (0..1 + rng.below(3))
                    .map(|_| {
                        let len = 1000 + rng.below(3000);
                        (len, chunk_hits(&mut rng, len, false))
                    })
                    .collect();
                let worker = &mut workers[ordinal % 2];
                let known = ordinal == first && worker.begin_first();
                assert_eq!(known, ordinal == first);
                let got = search(worker, &chunks, &mut 0);
                searched.push((chunks, got, worker.hand_over(known)));
                ordinal += 1;
            }
            for (at, (chunks, got, found)) in (first..).zip(searched) {
                with_history +=
                    usize::from(at == first && lengths_of(&ncbi).iter().any(|&n| n > 1));
                let want = search(&mut ncbi, &chunks, &mut 0);
                if at == first {
                    assert!(matches!(&found, HandOver::After(_)));
                    assert_eq!(got, want, "the first sequence of a segment");
                }
                let check = &mut *handed_over.check();
                match settle(check, found, &chunks, (&got, &want), &ncbi, &mut 0) {
                    Settled::Again => again += 1,
                    _ => stand += usize::from(at > first),
                }
                assert_eq!(lengths(&check.lengths), lengths_of(&ncbi));
                assert_eq!(check.lengths.offset, ncbi.offset);
                handed_over.done(at);
            }
            alone += usize::from(is_alone);
        }
    }
    eprintln!(
        "searched alone {alone}, first with a history {with_history}, searched again {again}, \
         stand {stand}"
    );
    for reached in [alone, with_history, again, stand] {
        assert!(reached > 0);
    }
}

// A worker's long sequences, whose chunks other tables searched (`collect_subject_prelim`): when
// every sequence before one has been handed over, its merge takes the history over and settles each
// chunk by itself; else its chunks wait for its hand-over. Both give NCBI's decisions, lengths and
// offset.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn long_sequences_that_take_the_history_over_give_one_thread_decisions() {
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let handed_over = Arc::new(HandedOver::new(0));
    let mut ncbi = DiagHashTable::new(0);
    let (mut worker, mut chunk_table) = (DiagHashTable::new(0), DiagHashTable::new(0));
    worker.begin_worker(&handed_over);
    chunk_table.begin_spec();
    assert!(chunk_table.take_over(0).is_none(), "no worker's table");
    let (mut taken, mut waited, mut again, mut stand_after_again) = (0, 0, 0, 0);
    let mut quiet = 0;
    for ordinal in 0..600 {
        if ordinal % 10 == 5 {
            ncbi.offset = i32::MAX / 4 - 5_000;
            handed_over.check().lengths.offset = ncbi.offset;
        }
        let chunks: Vec<Chunk> = (0..3)
            .map(|_| {
                if rng.below(4) == 0 {
                    return quiet_chunk(&mut rng, false);
                }
                let len = 1000 + rng.below(3000);
                (len, chunk_hits(&mut rng, len, false))
            })
            .collect();
        let mut got = Vec::new();
        let mut found = Vec::new();
        for chunk in chunks.chunks(1) {
            got.extend(search(&mut chunk_table, chunk, &mut 0));
            found.push(chunk_table.hand_over(false));
        }
        quiet += found
            .iter()
            .filter(|found| matches!(found, HandOver::Quiet { .. }))
            .count();
        assert!(
            worker.take_over(ordinal + 1).is_none(),
            "a sequence before it is still to be handed over"
        );
        if rng.below(3) == 0 {
            waited += 1;
            let asks = found.iter().any(|f| matches!(f, HandOver::Searched(_)));
            for found in found {
                worker.append_spec_chunks(found);
            }
            assert!(worker.take_over(ordinal).is_none(), "its chunks wait");
            let want = search(&mut ncbi, &chunks, &mut 0);
            // (Three chunks without a hit pass, and would wait for the next record.)
            let found = if asks {
                worker.hand_over_kept(false, true).expect("it is kept")
            } else {
                worker.hand_over(false)
            };
            assert!(matches!(&found, HandOver::Searched(found) if chunks_in(found) == 3));
            let decisions = (&got[..], &want[..]);
            let check = &mut *handed_over.check();
            settle(check, found, &chunks, decisions, &ncbi, &mut 0);
        } else {
            taken += 1;
            let mut check = worker.take_over(ordinal).expect("it is the next sequence");
            let mut searched_again = false;
            for ((chunk, got), found) in chunks.chunks(1).zip(got.chunks(1)).zip(found) {
                let want = search(&mut ncbi, chunk, &mut 0);
                match settle(&mut check, found, chunk, (got, &want), &ncbi, &mut 0) {
                    Settled::Again => {
                        again += 1;
                        searched_again = true;
                    }
                    _ => stand_after_again += usize::from(searched_again),
                }
            }
            check.begin_again(&mut worker);
            let found = worker.hand_over(false);
            assert!(matches!(&found, HandOver::After(_)));
            assert!(worker.is_spec(), "the next sequence has no history");
            assert!(handed_over.check().accepts(found).is_ok());
        }
        assert_eq!(lengths(&handed_over.check().lengths), lengths_of(&ncbi));
        assert_eq!(handed_over.check().lengths.offset, ncbi.offset);
        handed_over.done(ordinal);
    }
    eprintln!(
        "took over {taken}, waited {waited}, chunks searched again {again}, \
         chunks after one that stand {stand_after_again}, chunks without a hit {quiet}"
    );
    for reached in [taken, waited, again, stand_after_again, quiet] {
        assert!(reached > 0);
    }
}
