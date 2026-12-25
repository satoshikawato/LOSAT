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

/// NCBI's one-hit decision (`s_BlastnDiagHashExtendInitialHit`, na_ungapped.c:832-948, window 0,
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
    advance_diag_table_offset(
        &mut dto,
        0,
        3000,
        false,
        &mut [],
        &mut [],
        std::slice::from_mut(&mut h),
    );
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
    while pos < len - 100 {
        pos += rng.below(24);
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
    // Near the offset's limit, so that the one-thread table is emptied during the run.
    ncbi.offset = i32::MAX / 4 - 40_000;
    l.offset = ncbi.offset;
    let mut dto = 0i32;
    let (mut taken, mut flipped, mut resets) = (0, 0, 0);
    for _ in 0..400 {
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
            std::slice::from_mut(&mut ncbi),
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
    assert!(taken > 0 && resets > 0);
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
    ncbi.offset = i32::MAX / 4 - 60_000;
    let mut check = OrdinalCheck::new(0);
    check.lengths = ChainLengths::of_table(&ncbi);
    worker.begin_spec();
    let (mut dto, mut taken, mut again, mut resets, mut later_flips) = (0i32, 0, 0, 0, 0);
    for _ in 0..200 {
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
                std::slice::from_mut(&mut ncbi),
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
                std::slice::from_mut(&mut worker),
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
                    std::slice::from_mut(&mut exact),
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
