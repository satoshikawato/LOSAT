//! Tests of the search without the one-thread history (`diag_spec.rs`): against NCBI's table as
//! the one-thread search keeps it (`DiagHashTable` with the cells of every earlier chunk).
use super::super::{advance_diag_table_offset, diag_hash_insert_window, DiagHashTable};
use super::*;

/// One hit as the scan hands it to the table: its diagonal, its subject offset (chunk
/// coordinates), the end it writes, whether its word is masked (no insert), and whether its extension
/// is saved.
#[derive(Clone, Copy, Debug)]
struct Hit {
    diag: i32,
    s_off: i32,
    end: i32,
    masked: bool,
    saved: bool,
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
/// that stands may differ there.
fn inserted(decisions: &[Vec<Decision>]) -> Vec<Vec<bool>> {
    let of = |chunk: &Vec<Decision>| chunk.iter().map(|&d| d == Decision::Inserted).collect();
    decisions.iter().map(of).collect()
}

/// Which hits of `chunks` were saved: what the gapped stage gets, in the order of the scan.
fn saved(chunks: &[Chunk], decisions: &[Vec<Decision>]) -> Vec<Vec<bool>> {
    let of = |((_, hits), made): (&Chunk, Vec<bool>)| {
        hits.iter()
            .zip(made)
            .map(|(h, made)| h.saved && made)
            .collect()
    };
    chunks.iter().zip(inserted(decisions)).map(of).collect()
}

/// NCBI's one-hit decision (`s_BlastnDiagHashExtendInitialHit`, na_ungapped.c:832-944, window 0,
/// word 28) on `h`.
fn one_hit(h: &mut DiagHashTable, hit: Hit) -> Decision {
    let w = diag_hash_insert_window(0, 0, 28);
    assert_eq!(w, -27);
    let s_off_pos = hit.s_off + h.offset;
    if h.is_verify() && !h.follows(hit.diag) {
        return Decision::Rejected;
    }
    let last_hit = h.retrieve(hit.diag).map_or(0, |c| c.0);
    let writes = HitWrites {
        level: hit.end + h.offset,
        saved: hit.saved,
        extended: !hit.bounded,
    };
    if s_off_pos < last_hit {
        if h.asks_rejected(hit.diag, s_off_pos, last_hit) && !hit.masked {
            let walked = if hit.bounded { 0 } else { hit.end - hit.s_off };
            h.note_rejected(hit.diag, s_off_pos, writes, walked as usize, w);
        }
        return Decision::Rejected;
    }
    if hit.masked {
        return Decision::Masked;
    }
    h.note_extended(!hit.bounded);
    if !hit.bounded {
        h.note_walked((hit.end - hit.s_off) as usize);
    }
    h.insert_plain(hit.diag, writes.level, 0, hit.saved, s_off_pos, w);
    Decision::Inserted
}

fn hit(diag: i32, s_off: i32, end: i32) -> Hit {
    Hit {
        diag,
        s_off,
        end,
        masked: false,
        saved: true,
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

/// The search of a sequence on `h`: every chunk's decisions, and its end.
fn search(h: &mut DiagHashTable, chunks: &[Chunk]) -> Vec<Vec<Decision>> {
    search_with(h, chunks, Some(ROOMY), 0)
}

/// The bytes and the letters that no chunk of these tests spends on its notes.
const ROOMY: (usize, u64) = (1 << 30, 1 << 30);

/// The chunk of `h` that begins may spend `bytes` and `letters` on its notes, whatever its length is.
fn allow(h: &mut DiagHashTable, (bytes, letters): (usize, u64)) {
    if let Some(spec) = h.spec.as_deref_mut() {
        (spec.room, spec.walk) = (Some(bytes), letters);
    }
}

/// What the chunk of `h` may still spend on its notes, in bytes and letters; `None` when it takes none.
fn spend_left(h: &DiagHashTable) -> Option<(usize, u64)> {
    let spec = h.spec.as_deref().expect("a table without the history");
    spec.room.map(|room| (room, spec.walk))
}

/// `search` whose chunks may `spend` so much on their notes each (`allow`; `None`: what
/// `spec_chunk_begin` gives them, in one stretch). With `parts`, the second half of a
/// chunk's hits on a table without the history is a stage split into so many partitions
/// (`x_pair_seed_part.rs`).
fn search_with(
    h: &mut DiagHashTable,
    chunks: &[Chunk],
    spend: Option<(usize, u64)>,
    parts: usize,
) -> Vec<Vec<Decision>> {
    let mut dto = 0i32;
    let mut decisions = Vec::new();
    h.spec_stretch_begin();
    for (len, hits) in chunks {
        let len = *len as usize;
        h.spec_chunk_begin(len);
        if h.skips_scan() {
            decisions.push(vec![Decision::Rejected; hits.len()]);
            advance_diag_table_offset(&mut dto, 0, len, false, &mut [], &mut [], h);
            continue;
        }
        if let Some(spend) = spend {
            allow(h, spend);
        }
        let split = h.is_spec() && !h.is_verify() && parts > 0;
        let cut = if split { hits.len() / 2 } else { hits.len() };
        let mut got: Vec<Decision> = hits[..cut].iter().map(|&hit| one_hit(h, hit)).collect();
        got.resize(hits.len(), Decision::Masked);
        let mut tables: Vec<DiagHashTable> = Vec::new();
        for part in 0..if split { parts } else { 0 } {
            let mut table = DiagHashTable::new(0);
            table.cells.copy_part(&h.cells, part, parts);
            table.offset = h.offset;
            table.x_begin_part(h, part, parts);
            for (at, &hit) in hits.iter().enumerate().skip(cut) {
                if bucket_of(hit.diag) % parts == part {
                    got[at] = one_hit(&mut table, hit);
                }
            }
            tables.push(table);
        }
        for table in &mut tables {
            h.x_end_part(table);
        }
        decisions.push(got);
        advance_diag_table_offset(&mut dto, 0, len, false, &mut [], &mut [], h);
    }
    decisions
}

/// The most cells that a chunk made in each bucket (`Spec::had`) before a stretch's first chunk.
const NO_CELLS: [u32; DIAGHASH_NUM_BUCKETS] = [0; DIAGHASH_NUM_BUCKETS];

/// Of each of `chunks` (`Packed::chunks`), whether it dropped its notes for their cost: a bucket has
/// none though its reach is above the cells that the stretch's chunks before it made there, `had` at
/// first.
fn dropped_in(mut chunks: &[u32], had: &mut [u32; DIAGHASH_NUM_BUCKETS]) -> Vec<bool> {
    std::iter::from_fn(|| next_chunk(&mut chunks))
        .map(|chunk| {
            let (mut stepped, mut without) = (false, false);
            for b in chunk.histories() {
                let had = &mut had[usize::from(b.bucket)];
                stepped |= b.reach == u32::MAX;
                without |= b.reach > *had && b.notes.is_empty();
                *had = b.made.max(*had);
            }
            without && !stepped
        })
        .collect()
}

/// The chunks that `found` hands over.
fn chunks_in(found: &Packed) -> usize {
    let mut left = found.chunks();
    std::iter::from_fn(|| next_chunk(&mut left)).count()
}

/// How a sequence was settled at its hand-over: every reach was at most its length, the replay found
/// the one-thread decisions, or others that save the same hits (`Repaired`), the second scan found one of
/// the two (`Scanned`), or the sequence was searched again, for a saved hit that differs or
/// (`AgainAlike`) because its scan stepped back.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Settled {
    Passed,
    Replayed,
    Repaired,
    Scanned,
    Again,
    AgainAlike,
}

/// Whether every reach of the sequence of `found` is at most its length, chunk after chunk, with
/// `lengths` before the sequences that come with it.
fn passes(mut lengths: ChainLengths, found: &Packed) -> bool {
    let (mut before, mut chunks) = found.parts();
    while let Some(chunk) = next_chunk(&mut before) {
        lengths.after(&chunk);
        lengths.end_chunk(chunk.len as usize);
    }
    std::iter::from_fn(|| next_chunk(&mut chunks)).all(|chunk| {
        let passes = (chunk.histories()).all(|b| b.reach <= lengths.of(b.bucket));
        if passes {
            lengths.after(&chunk);
            lengths.end_chunk(chunk.len as usize);
        }
        passes
    })
}

/// The hand-over of `chunks`, for which a worker made the decisions `got` and NCBI's table `want`
/// (`ncbi` is that table after them): what stands are the hits that NCBI saves, with its lengths and
/// offset after them, and the counters are those of one search on its table.
fn settle(
    check: &mut OrdinalCheck,
    found: HandOver,
    chunks: &[Chunk],
    (got, want): (&[Vec<Decision>], &[Vec<Decision>]),
    ncbi: &DiagHashTable,
) -> Settled {
    let (first_search, passes) = match &found {
        HandOver::Searched(found) => (found.counts(), passes(check.lengths.clone(), found)),
        _ => (ChunkCounts::default(), true),
    };
    let mut table = DiagHashTable::new(0);
    let taken_back = std::cell::RefCell::new(Vec::new());
    let mut scanned = None;
    let settled = match check.accepts(found) {
        Ok(added) => {
            let extended = counts_of(chunks, want).extended;
            let first = counts_of(chunks, got).extended;
            assert_eq!(first.wrapping_add_signed(added), extended, "extensions");
            match inserted(got) == inserted(want) {
                true if passes => Settled::Passed,
                true => Settled::Replayed,
                false => {
                    assert!(!passes, "every decision of a sequence that passes stands");
                    assert_eq!(saved(chunks, got), saved(chunks, want));
                    Settled::Repaired
                }
            }
        }
        Err(unsettled) => {
            let Ok(again) = check.search_again(
                unsettled,
                &mut table,
                |table| table,
                |counts| taken_back.borrow_mut().push(counts),
                |table| {
                    let verify = table.is_verify();
                    let decisions = search(table, chunks);
                    if verify {
                        assert!(scanned.is_none(), "one second scan");
                        scanned = Some(counts_of(chunks, &decisions).extended);
                    }
                    Ok::<_, std::convert::Infallible>(decisions)
                },
            );
            let taken_back = taken_back.into_inner();
            match again {
                None => {
                    assert_eq!(saved(chunks, got), saved(chunks, want));
                    // The counters are those of one search on NCBI's table.
                    let [second_scan] = taken_back[..] else {
                        panic!("the second scan's counts are taken back");
                    };
                    let scanned = scanned.expect("a second scan");
                    let counted = counts_of(chunks, got).extended + scanned;
                    let left = counted.wrapping_sub(second_scan.extended);
                    assert_eq!(left, counts_of(chunks, want).extended, "extensions");
                    Settled::Scanned
                }
                Some(again) => {
                    assert_eq!(again, want, "searched again: decisions");
                    let mut expected = vec![first_search];
                    if let Some(extended) = scanned {
                        let scan = ChunkCounts::default();
                        expected.insert(0, ChunkCounts { extended, ..scan });
                    }
                    assert_eq!(taken_back, expected);
                    if saved(chunks, got) == saved(chunks, want) {
                        Settled::AgainAlike
                    } else {
                        Settled::Again
                    }
                }
            }
        }
    };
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
            let got = search(&mut worker, &chunks);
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
            let want = search(&mut ncbi, &chunks);
            settle(&mut check, found, &chunks, (&got, &want), &ncbi)
        })
        .into();
    assert_eq!(settled.remove(1), settled[1]);
    (record, settled)
}

/// The chain's order decides the last two hits of `order_case`: with fewer old cells than its reach
/// it is searched again, or stands when those two hits are not saved. Without them the order decides
/// nothing, and the replay finds that out.
#[test]
fn chain_order_case_checked_against_every_history() {
    use Settled::{Again, Passed, Repaired, Replayed};
    let b = 7;
    let mut hits = order_case(b);
    let mut spec = DiagHashTable::new(0);
    spec.begin_spec();
    // In the order the cells were made, C takes X's cell: D is rejected, E is not.
    let got = search(&mut spec, &[(8000, hits.clone())]);
    assert_eq!(inserted(&got), [[true, true, true, false, true]]);
    let (record, settled) = against_old_cells(b, &hits);
    assert_eq!(record, (2, 2));
    assert_eq!(settled, [Again, Again, Passed, Passed, Passed]);
    for (d, e) in [(false, false), (true, false), (false, true)] {
        (hits[3].saved, hits[4].saved) = (d, e);
        let (record, settled) = against_old_cells(b, &hits);
        assert_eq!(record, (2, 2));
        let other = if d || e { Again } else { Repaired };
        assert_eq!(settled, [other, other, Passed, Passed, Passed]);
    }
    hits.truncate(3);
    let (record, settled) = against_old_cells(b, &hits);
    assert_eq!(record, (2, 2));
    assert_eq!(settled, [Replayed, Replayed, Passed, Passed, Passed]);
}

/// The runs of a bucket (module doc, item 5): a run whose reach is at most the cells made before it
/// does not count, one that reaches further does, and a hit before a closed run's end gives the
/// largest reach, which only a search again can settle.
#[test]
fn runs_of_a_bucket_count_only_past_the_cells_before_them() {
    use Settled::{Again, AgainAlike, Passed, Replayed};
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
    assert_eq!(settled, [Again, Again, Replayed, Replayed, Passed]);
    // A scan that steps back into the first run after it was closed: a hit that the last run's cell
    // rejects.
    let mut back = repeated.clone();
    back.push(hit(b + 512 * 7, 984, 1100));
    let (record, settled) = against_old_cells(b, &back);
    assert_eq!(record, (2, u32::MAX));
    assert_eq!(settled, [Again, Again, AgainAlike, AgainAlike, AgainAlike]);
    // And one that inserts (no cell is writable there, so it makes a third one).
    let mut back = repeated;
    back.push(hit(b + 512 * 6, 980, 1000));
    let (record, settled) = against_old_cells(b, &back);
    assert_eq!(record, (3, u32::MAX));
    assert_eq!(settled, [Again, Again, AgainAlike, AgainAlike, AgainAlike]);
}

/// The notes of the one bucket of `hits`, a chunk of 8,000 letters.
fn notes_of(hits: &[Hit]) -> Vec<u32> {
    let mut worker = DiagHashTable::new(0);
    worker.begin_spec();
    search(&mut worker, &[(8000, hits.to_vec())]);
    let HandOver::Searched(found) = worker.hand_over(false) else {
        panic!("a table without the history hands over chunks");
    };
    let [history] = histories(found.chunks())[..] else {
        panic!("one bucket");
    };
    history.notes.to_vec()
}

/// A run after one with notes has none itself when it looks no further than the cells that the
/// one-thread chain has for sure: only the most cells that such runs wrote are kept.
#[test]
fn a_run_without_a_question_keeps_no_notes() {
    let at = |start: i32| {
        let moved = move |h: Hit| hit(h.diag, h.s_off + start, h.end + start);
        order_case(7).into_iter().map(moved)
    };
    // Its third hit may write the first cell or the second.
    let one = notes_of(&order_case(7));
    assert_eq!(
        one.len(),
        1 + 4 * 6,
        "the word's length, the start, two cells and three hits"
    );
    // Again, and a run that writes five cells with no choice between them.
    let wide = (0..5).map(|k| hit(7 + 512 * (10 + k), 6000 + k, 7000));
    let more: Vec<Hit> = at(0).chain(at(2000)).chain(at(4000)).chain(wide).collect();
    let notes = notes_of(&more);
    assert_eq!(notes[..one.len()], one);
    assert_eq!(notes[one.len()..], [5, 0, 0, RUN]);
    let (record, settled) = against_old_cells(7, &more);
    assert_eq!(record, (5, 2));
    assert_eq!(settled[2..], [Settled::Passed; 3]);
    // A run that writes one cell leaves nothing: every chain has a cell by then.
    let single: Vec<Hit> = at(0).chain([hit(7 + 512 * 10, 2000, 2100)]).collect();
    assert_eq!(notes_of(&single), one);
    let (record, settled) = against_old_cells(7, &single);
    assert_eq!(record, (2, 2));
    assert_eq!(settled[2..], [Settled::Passed; 3]);
}

/// A run ends past the levels of all its cells, the first one's too, which was written before the
/// bucket had a state; the cells made before it do not count in the runs after it.
#[test]
fn runs_end_past_every_level_of_a_bucket() {
    use Settled::{Passed, Replayed};
    let of = |hits: [(i32, i32); 4]| -> Vec<Hit> {
        let diags = (3..).map(|k| 7 + 512 * k);
        diags.zip(hits).map(|(d, h)| hit(d, h.0, h.1)).collect()
    };
    // The third hit is past one of the two cells, the last one is less than a word past both.
    for ends in [[1000, 3000], [3000, 2000]] {
        let hits = of([(100, ends[0]), (200, ends[1]), (2100, 2990), (3010, 3100)]);
        let (record, settled) = against_old_cells(7, &hits);
        assert_eq!(record, (2, 2));
        assert_eq!(settled, [Replayed, Replayed, Passed, Passed, Passed]);
    }
    // The third hit ends the run, and the last one could take its cell or the second one's.
    let hits = of([(100, 1000), (200, 1000), (2000, 2010), (2020, 2030)]);
    let (record, settled) = against_old_cells(7, &hits);
    assert_eq!(record, (2, 0));
    assert_eq!(settled, [Passed; 5]);
}

/// A run is noted from the first insert on that has a choice between its cells: the notes start with
/// the cells as they are then, and the hits before it are not in them, rejected or not. The replay from
/// there gives the one-thread table's decisions for every length.
#[test]
fn notes_start_with_the_cells_at_the_first_choice() {
    let b = 7;
    let [x, y, z, u] = [5, 6, 7, 8].map(|k| b + 512 * k);
    let mut hits = vec![
        hit(x, 100, 1010),
        hit(y, 900, 950),
        // On its own diagonal, then a hit that this level rejects.
        hit(y, 950, 1100),
        hit(y, 1000, 1040),
        // Only the cell of `x` is stale; without it the next hit is not rejected, and makes a cell.
        hit(z, 990, 1200),
        hit(x, 1000, 1030),
    ];
    assert_eq!(notes_of(&hits), [0; 0], "no choice, no notes");
    // The cells of `y` and of `x` are stale.
    hits.push(hit(u, 1080, 1300));
    // Its level can be gone in the one-thread chain; the level that rejects the hit after cannot.
    hits.push(Hit {
        saved: false,
        ..hit(x, 1020, 1048)
    });
    hits.push(hit(z, 1150, 1178));
    let diag = |diag: i32| diag as u32;
    let want = [
        [0, 0, 0, RUN],
        [diag(z), 0, 1200, CELL],
        [diag(y), 0, 1100, CELL],
        [diag(x), 0, 1030, CELL],
        [diag(u), 1080, 1300, SAVED | EXTENDED],
        [diag(x), 1020, 1048, REJECTED | EXTENDED],
    ];
    assert_eq!(notes_of(&hits), [&[28][..], want.as_flattened()].concat());
    let (record, settled) = against_old_cells(b, &hits);
    assert_eq!(record, (3, 3));
    use Settled::{Passed, Repaired};
    assert_eq!(settled, [Repaired, Repaired, Repaired, Passed, Passed]);
}

/// What `chunks` (`Packed::chunks`) say of each bucket, chunk after chunk.
fn histories(mut chunks: &[u32]) -> Vec<BucketHistory<'_>> {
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
                // (Notes only with a reach, and some with none.)
                let notes: &[u32] = if reach == 0 || made == 1 {
                    &[]
                } else {
                    &[28, 5, 0, 0, RUN]
                };
                let history = BucketHistory {
                    bucket,
                    made,
                    reach,
                    notes,
                };
                let before = words.len();
                push_history(&mut words, history);
                let fits = made < 1 << MADE_BITS && reach < WIDE;
                let noted = if reach == 0 { 0 } else { 1 + notes.len() };
                assert_eq!(words.len() - before, noted + if fits { 1 } else { 3 });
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
        search(&mut worker, &[(5000, hits)]);
        let HandOver::Searched(found) = worker.hand_over(false) else {
            panic!("a sequence with an extension");
        };
        found
    };
    assert_eq!(searched(ones.to_vec()).chunks(), [5000]);
    let found = searched([&three[..], &ones].concat());
    let [a, b, c, d] = three.map(|hit| hit.diag as u32);
    // (With the table's offset, which the chunk of the first search moved on by its 5,000 letters.)
    let kind = SAVED | EXTENDED;
    let mut notes = vec![28, 0, 0, 0, RUN, a, 0, 6000, CELL, b, 0, 6000, CELL];
    notes.extend([c, 0, 6100, CELL, d, 6050, 7000, kind]);
    let history = BucketHistory {
        bucket: 69,
        made: 3,
        reach: 2,
        notes: &notes,
    };
    assert_eq!(histories(found.chunks()), [history]);
    // The chunk's length, the size of the rest, the history, the size of the notes and the notes.
    assert_eq!(found.chunks().len(), 4 + notes.len());
    let words = next_chunk(&mut found.chunks()).expect("a chunk");
    let mut check = ChainLengths::new(0);
    let mut others = Vec::new();
    let quiet = BucketHistory {
        bucket: 5,
        made: 4,
        reach: 0,
        notes: &[],
    };
    push_history(&mut others, quiet);
    push_history(
        &mut others,
        BucketHistory {
            notes: &[],
            ..history
        },
    );
    let without_notes = ChunkWords {
        len: 5000,
        others: &others,
    };
    let refused = check.take(&without_notes);
    assert_eq!(
        refused,
        Err(Fails::NoNotes),
        "a reach of 2 on an empty chain"
    );
    assert_eq!(check.len, [0; DIAGHASH_NUM_BUCKETS], "unchanged");
    let mut want = [0; DIAGHASH_NUM_BUCKETS];
    // (On the first two lengths the notes are replayed: no later hit reads the cells.)
    for len in [0, 1, 2, 3, 7] {
        check.len[69] = len;
        want[69] = len.max(3);
        assert_eq!(check.take(&words), Ok(0));
        assert_eq!(check.len, want);
    }
    // An emptied table forgets them (blast_extend.c:174-179).
    check.offset = i32::MAX;
    check.end_chunk(9);
    assert_eq!(check.len, [0; DIAGHASH_NUM_BUCKETS]);
}

/// A run with the one-thread decisions that leaves the one-thread chain a cell shorter than the first
/// search's (found by the random streams): the runs after it do not count, and are replayed all the
/// same.
#[test]
fn the_runs_after_a_shorter_one_thread_chain_are_replayed() {
    let hits: Vec<Hit> = [
        (3, 23, 54),
        (0, 46, 77),
        (5, 66, 96),
        (6, 68, 100),
        (1, 82, 112),
        (4, 95, 124),
        (1, 67, 95),
        (0, 71, 100),
        (2, 72, 102),
        (4, 94, 122),
        (4, 169, 200),
        (5, 172, 204),
        (4, 184, 215),
    ]
    .map(|(k, s_off, end)| hit(7 + 512 * k, s_off, end))
    .into();
    let (record, settled) = against_old_cells(7, &hits);
    assert_eq!(record, (4, 2));
    assert_eq!(settled[0], Settled::Replayed);
    assert_eq!(settled[2..], [Settled::Passed; 3]);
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
        let bounded = hits.len() % 5 == 0;
        let saved = !bounded && rng.below(2) == 0;
        hits.push(Hit {
            diag,
            s_off,
            end: s_off + 28 + rng.below(40),
            masked: rng.below(10) == 0,
            saved,
            bounded,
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
    let (mut passed, mut replayed, mut repaired, mut again) = (0, 0, 0, 0);
    let (mut resets, mut later_differences, mut alike) = (0, 0, 0);
    let (mut stepped_again, mut long_replays, mut short_runs) = (0, 0, 0);
    let (mut dropped_again, mut dropped_passed, mut dropped_for_letters) = (0, 0, 0);
    let (mut scanned, mut scanned_differ, mut scanned_long) = (0, 0, 0);
    let mut scanned_for_cells = 0;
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
                    let mut hits = chunk_hits(&mut rng, len, steps_back);
                    if sequence % 8 == 7 {
                        // Each hit again and again at its place, which every table rejects: the
                        // rejected hits walk more letters than the chunk's own extensions.
                        hits = hits.into_iter().flat_map(|hit| [hit; 8]).collect();
                    }
                    (len, hits)
                })
                .collect();
            let before = ncbi.offset;
            let want = search(&mut ncbi, &chunks);
            resets += usize::from(ncbi.offset < before);
            let known = sequence == 0 && worker.begin_first();
            assert_eq!(known, sequence == 0);
            // Every fourth sequence has room for few notes, or for no more letters of rejected hits than
            // its own extensions walk.
            let spend = match sequence % 8 {
                3 => (250, ROOMY.1),
                7 => (ROOMY.0, 0),
                _ => ROOMY,
            };
            let parts = [0, 0, 2, 8, 3][sequence % 5];
            let got = search_with(&mut worker, &chunks, Some(spend), parts);
            let found = worker.hand_over(known);
            assert!(worker.spec.is_some(), "the next sequence has no history");
            let (stepped, dropped) = match &found {
                HandOver::After(_) => {
                    assert!(known);
                    assert_eq!(got, want, "the first sequence: decisions");
                    (false, false)
                }
                HandOver::Searched(searched) => {
                    assert!(!known);
                    assert_eq!(chunks_in(searched), chunks.len(), "one record per chunk");
                    let expected = counts_of(&chunks, &got);
                    assert_eq!(searched.counts(), expected, "the worker's extensions");
                    let buckets = histories(searched.chunks());
                    let notes = |b: &BucketHistory| match b.notes.split_first() {
                        Some((_, notes)) => notes.as_chunks::<4>().0.to_vec(),
                        None => Vec::new(),
                    };
                    let mut runs = buckets.iter().flat_map(|b| notes(b).into_iter().skip(1));
                    short_runs += usize::from(runs.any(|n| n[3] == RUN && n[0] > 0));
                    let stepped = buckets.iter().any(|b| b.reach == u32::MAX);
                    let dropped =
                        dropped_in(searched.chunks(), &mut NO_CELLS.clone()).contains(&true);
                    assert!(spend != ROOMY || !dropped);
                    dropped_for_letters += usize::from(spend.1 == 0 && dropped);
                    (stepped, dropped)
                }
                HandOver::Nothing | HandOver::Later | HandOver::Quiet { .. } => {
                    panic!("a sequence has hits")
                }
            };
            let decisions = (&got[..], &want[..]);
            match settle(&mut check, found, &chunks, decisions, &ncbi) {
                Settled::Passed => {
                    passed += usize::from(!known);
                    dropped_passed += usize::from(dropped);
                    assert!(!stepped, "no length passes a scan that stepped back");
                }
                Settled::Replayed => {
                    replayed += 1;
                    assert!(!stepped, "no notes of a scan that stepped back");
                    long_replays += usize::from(chunks.len() > 1);
                }
                Settled::Repaired => {
                    repaired += 1;
                    assert!(!stepped, "no notes of a scan that stepped back");
                }
                Settled::Scanned => {
                    scanned += 1;
                    assert!(!stepped, "a second scan for nothing");
                    // (A chain shorter than the cells of an earlier chunk: a decision of that chunk
                    // differs, or the table was emptied after it.)
                    scanned_for_cells += usize::from(!dropped);
                    scanned_differ += usize::from(inserted(&got) != inserted(&want));
                    scanned_long += usize::from(chunks.len() > 1);
                }
                Settled::Again => {
                    again += 1;
                    stepped_again += usize::from(stepped);
                    dropped_again += usize::from(dropped);
                    later_differences += usize::from(got[0] == want[0]);
                }
                Settled::AgainAlike => {
                    alike += 1;
                    assert!(stepped, "searched again for nothing");
                }
            }
        }
    }
    eprintln!(
        "passed {passed}, replayed {replayed} ({long_replays} of several chunks), runs without \
         notes after others {short_runs}, repaired {repaired}, searched again {again} \
         ({later_differences} at a later chunk, {stepped_again} stepped back, {dropped_again} \
         dropped their notes), a second scan alone {scanned} ({scanned_differ} with other decisions, \
         {scanned_long} of several chunks, {scanned_for_cells} for a chain shorter than an earlier chunk's), alike {alike}, passed without notes {dropped_passed}, dropped for \
         their letters {dropped_for_letters}, emptied {resets}"
    );
    for reached in [
        passed,
        replayed,
        repaired,
        long_replays,
        short_runs,
        again,
        later_differences,
        stepped_again,
        dropped_again,
        scanned,
        scanned_differ,
        scanned_long,
        scanned_for_cells,
        dropped_passed,
        dropped_for_letters,
        resets,
    ] {
        assert!(reached > 0);
    }
}

/// The hits of a tandem repeat of `unit` letters: every `step` letters one on each of `copies`
/// diagonals, whose alignments end here and there, up to `long` letters on.
fn repeat_hits(
    rng: &mut Rng,
    len: i32,
    step: usize,
    (unit, copies): (i32, usize),
    long: u64,
) -> Vec<Hit> {
    let mut ends = vec![0; copies];
    let mut hits = Vec::new();
    for s_off in (0..len - 28).step_by(step) {
        for (copy, end) in ends.iter_mut().enumerate() {
            if *end < s_off + 28 {
                *end = (s_off + 28 + rng.below(long)).min(len);
            }
            hits.push(hit(unit * copy as i32, s_off, *end));
        }
    }
    hits
}

/// The bytes of the notes that `h` holds.
fn bytes_of_notes(h: &DiagHashTable) -> usize {
    let spec = h.spec.as_deref().expect("a table without the history");
    spec.notes.iter().map(|notes| 4 * notes.len()).sum()
}

/// The streams of a tandem repeat's hits that the two bounds are tested on, with their chunk's length.
fn repeat_cases(rng: &mut Rng) -> Vec<Chunk> {
    (0..108)
        .map(|case| {
            let len = [300, 2_000, 9_000][case % 3];
            let repeat = [(64, 40), (512, 6), (171, 30), (512, 2)][case % 4];
            let (step, long) = ([4, 60, 300][case / 12 % 3], [40, 700, 3000][case / 36]);
            (len, repeat_hits(rng, len, step, repeat, long))
        })
        .collect()
}

/// The notes of a chunk hold at most a quarter of a byte for each of its letters and the bytes of the
/// table's fixed arrays, while it is searched and in what it hands over, whatever its hits are; past
/// that there are none. (However much the rejected hits walk for them.)
#[test]
fn notes_never_hold_more_than_the_packed_sequence() {
    let mut rng = Rng(0xD129_0D3B_3F2A_1C95);
    let (mut kept, mut given_up) = (0, 0);
    let mut worker = DiagHashTable::new(0);
    for (case, (len, hits)) in repeat_cases(&mut rng).into_iter().enumerate() {
        let most = len as usize / 4 + FIXED_BYTES;
        worker.begin_spec();
        worker.spec_stretch_begin();
        worker.spec_chunk_begin(len as usize);
        assert_eq!(spend_left(&worker), Some((most, len as u64)));
        allow(&mut worker, (most, ROOMY.1));
        let mut had = 0;
        for &hit in &hits {
            one_hit(&mut worker, hit);
            let bytes = bytes_of_notes(&worker);
            assert!(bytes <= most, "case {case}: {bytes} bytes");
            assert!(bytes >= had || bytes == 0, "case {case}: all or none");
            had = bytes;
        }
        let mut dto = 0;
        let len = len as usize;
        advance_diag_table_offset(&mut dto, 0, len, false, &mut [], &mut [], &mut worker);
        let spec = worker.spec.as_deref().expect("a table without the history");
        assert!(spec.notes.iter().all(|notes| notes.capacity() == 0));
        assert_eq!(spend_left(&worker), None);
        if let HandOver::Searched(found) = worker.hand_over(false) {
            let buckets = histories(found.chunks());
            let bytes: usize = buckets.iter().map(|b| 4 * b.notes.len()).sum();
            assert!(bytes <= most, "case {case}: {bytes} bytes");
            kept += usize::from(bytes > 0);
            given_up += usize::from(dropped_in(found.chunks(), &mut NO_CELLS.clone()) == [true]);
        }
    }
    eprintln!("chunks with notes {kept}, that dropped them {given_up}");
    assert!(kept > 0 && given_up > 0);
}

/// The bytes of the notes of each chunk that `found` hands over, and whether it dropped them.
fn notes_in(found: &HandOver, had: &mut [u32; DIAGHASH_NUM_BUCKETS]) -> Vec<(usize, bool)> {
    let HandOver::Searched(found) = found else {
        return vec![(0, false)];
    };
    let mut left = found.chunks();
    std::iter::from_fn(|| next_chunk(&mut left))
        .map(|chunk| chunk.histories().map(|b| 4 * b.notes.len()).sum())
        .zip(dropped_in(found.chunks(), had))
        .collect()
}

/// A chunk's hits in one bucket, where an alignment over the whole chunk keeps the run open and, every
/// word's length, each of `copies` other diagonals has a hit whose alignment is its word. Every hit
/// inserts, and from the second round on each has a note: nothing but the room of the notes bounds them.
fn crowded_hits(len: i32, bucket: i32, copies: i32) -> Vec<Hit> {
    let mut hits = vec![hit(bucket, 0, len)];
    for s_off in (0..len - 28).step_by(28) {
        hits.extend((1..=copies).map(|copy| hit(bucket + 512 * copy, s_off, s_off + 28)));
    }
    hits
}

/// A sequence that hard masks cut into many short chunks: the notes of all its chunks so far hold at
/// most a quarter of a byte for each of their letters and the bytes of the table's fixed arrays once,
/// also where a stage is split. Searched in jobs of 50 chunks by another table, as the pool does, each
/// job does, whatever that table searched before it. A chunk past that drops its notes alone, and every
/// form gives the one-thread decisions. (The crowded chunks of a job would have about twice its room,
/// and each of them less than the fixed part of it.)
#[test]
fn the_notes_of_many_short_chunks_share_one_room() {
    const JOB: usize = 50;
    let mut rng = Rng(0xBF58_476D_1CE4_E5B9);
    let (mut kept, mut given_up, mut kept_after) = (0, 0, 0);
    let (mut stand, mut again, mut fullest) = (0, 0, 0);
    for case in 0..8 {
        let mut ncbi = DiagHashTable::new(0);
        let mut checks = [OrdinalCheck::new(0), OrdinalCheck::new(0)];
        let mut worker = DiagHashTable::new(0);
        let mut chunk_table = DiagHashTable::new(0);
        worker.begin_spec();
        chunk_table.begin_spec();
        for sequence in 0..3 {
            let chunks: Vec<Chunk> = (0..3 * JOB)
                .map(|_| {
                    let len = 400 + rng.below(1200);
                    let hits = match rng.below(4) {
                        0 => repeat_hits(&mut rng, len, 60, (171, 30), 40),
                        1 => repeat_hits(&mut rng, len, 60, (512, 6), 700),
                        2 => crowded_hits(len, [3, 7, 11][rng.below(3) as usize], 12),
                        _ => chunk_hits(&mut rng, len, false),
                    };
                    (len, hits)
                })
                .collect();
            let want = search(&mut ncbi, &chunks);
            // The chunks of `notes` are those of `chunks` from a stretch's start on.
            let mut holds = |chunks: &[Chunk], notes: &[(usize, bool)], at: &str| {
                assert_eq!(chunks.len(), notes.len(), "{at}");
                let (mut letters, mut bytes, mut before) = (0, 0, false);
                for ((len, _), &(more, dropped)) in chunks.iter().zip(notes) {
                    letters += *len as usize;
                    bytes += more;
                    let most = letters / 4 + FIXED_BYTES;
                    assert!(bytes <= most, "{at}: {bytes} bytes of {most}");
                    fullest = fullest.max(100 * bytes / most);
                    kept += usize::from(more > 0);
                    given_up += usize::from(dropped);
                    kept_after += usize::from(before && more > 0);
                    before |= dropped;
                }
            };
            let at = format!("case {case}, sequence {sequence}");
            let got = search_with(&mut worker, &chunks, None, [0, 3][case % 2]);
            let alone = worker.hand_over(false);
            holds(&chunks, &notes_in(&alone, &mut NO_CELLS.clone()), &at);
            // The jobs in any order on one table: what each hands over is the same.
            let mut jobs = |order: [usize; 3]| {
                let mut found = [const { Vec::new() }; 3];
                for job in order {
                    chunk_table.spec_stretch_begin();
                    for (len, hits) in chunks.chunks(JOB).nth(job).expect("three jobs") {
                        let (mut dto, len) = (0, *len as usize);
                        chunk_table.spec_chunk_begin(len);
                        let got: Vec<_> = (hits.iter())
                            .map(|&hit| one_hit(&mut chunk_table, hit))
                            .collect();
                        let h = &mut chunk_table;
                        advance_diag_table_offset(&mut dto, 0, len, false, &mut [], &mut [], h);
                        found[job].push((got, chunk_table.hand_over(false)));
                    }
                }
                found
            };
            let (found, other) = (jobs([0, 1, 2]), jobs([2, 0, 1]));
            let notes = |found: &[(Vec<Decision>, HandOver)]| {
                let mut had = NO_CELLS;
                (found.iter())
                    .flat_map(|(_, found)| notes_in(found, &mut had))
                    .collect::<Vec<_>>()
            };
            let mut got_in_jobs = Vec::new();
            let mut found_in_jobs = Vec::new();
            for (job, (found, other)) in found.into_iter().zip(&other).enumerate() {
                let notes_found = notes(&found);
                assert_eq!(notes_found, notes(other), "{at}: job {job}");
                let chunks = chunks.chunks(JOB).nth(job).expect("three jobs");
                holds(chunks, &notes_found, &format!("{at}, job {job}"));
                for (got, found) in found {
                    got_in_jobs.push(got);
                    found_in_jobs.push(found);
                }
            }
            // (As one record: `append_spec_chunks` has no form in a build without threads.)
            let in_jobs = HandOver::Searched(Packed::of(&searched_in(found_in_jobs)));
            for ((found, got), check) in [(alone, &got), (in_jobs, &got_in_jobs)]
                .into_iter()
                .zip(&mut checks)
            {
                match settle(check, found, &chunks, (got, &want), &ncbi) {
                    Settled::Again | Settled::AgainAlike => again += 1,
                    _ => stand += 1,
                }
            }
        }
    }
    eprintln!(
        "chunks with notes {kept} (after one without them {kept_after}), that dropped them {given_up}; \
         at most {fullest} % of a stretch's room taken; sequences that stand {stand}, searched again \
         {again}"
    );
    assert!(fullest >= 90, "no stretch has notes for its whole room");
    for reached in [kept, kept_after, given_up, stand, again] {
        assert!(reached > 0);
    }
}

/// One record of the chunks that `found` hands over one by one.
fn searched_in(found: Vec<HandOver>) -> Searched {
    let mut all = Searched::default();
    for found in found {
        match found {
            HandOver::Quiet { len, scans } => {
                all.words.push(len);
                all.counts.scans += u64::from(scans);
            }
            HandOver::Searched(found) => {
                all.words.extend_from_slice(found.chunks());
                all.counts += found.counts();
            }
            found => panic!("a chunk's record: {found:?}"),
        }
    }
    all.asks = true;
    all
}

/// The extensions of the rejected hits that a chunk notes walk at most its length and the letters that
/// its own extensions walked; the one that passes that is the last one. (However many notes there are.)
#[test]
fn rejected_hits_walk_no_more_for_the_notes_than_a_search_again() {
    let mut rng = Rng(0xA076_1D64_78BD_642F);
    let (mut noted, mut given_up) = (0, 0);
    let mut worker = DiagHashTable::new(0);
    for (case, (len, hits)) in repeat_cases(&mut rng).into_iter().enumerate() {
        worker.begin_spec();
        worker.spec_chunk_begin(len as usize);
        allow(&mut worker, (ROOMY.0, len as u64));
        // The letters of the chunk and its own extensions, and those walked for the notes.
        let (mut most, mut walked) = (len as u64, 0);
        for &hit in &hits {
            let before = (spend_left(&worker).is_some(), bytes_of_notes(&worker));
            let letters = (hit.end - hit.s_off) as u64;
            let decision = one_hit(&mut worker, hit);
            let after = (spend_left(&worker).is_some(), bytes_of_notes(&worker));
            if decision == Decision::Inserted {
                most += letters;
                assert_eq!(
                    after.0, before.0,
                    "case {case}: an insert walks nothing more"
                );
            } else if after != before {
                walked += letters;
                noted += 1;
                assert_eq!(after.0, walked <= most, "case {case}: {walked} of {most}");
                assert!(before.0, "case {case}: a note after the notes were dropped");
            }
            assert!(after.0 || after.1 == 0, "case {case}: all or none");
        }
        given_up += usize::from(spend_left(&worker).is_none());
        worker.spec_chunk_end(len as usize);
        worker.hand_over(false);
    }
    eprintln!("rejected hits noted {noted}, chunks that dropped their notes {given_up}");
    assert!(noted > 0 && given_up > 0 && given_up < 108);
}

/// A chunk whose notes cost more than it may spend drops them all and keeps the reaches: longer chains pass
/// it, shorter ones search it again. A stage split into partitions drops them for the whole chunk, also
/// when one partition alone spends its share and another one has notes from before.
#[test]
fn a_chunk_that_drops_its_notes_passes_by_length_or_is_scanned_again() {
    let mut rng = Rng(0x94D0_49BB_1331_11EB);
    let (mut passed, mut scanned, mut again) = (0, 0, 0);
    for case in 0..40 {
        // In every other case the first half has hits of bucket 7 alone, the second half of bucket 3.
        let len = 6000;
        let mut hits = chunk_hits(&mut rng, len, false);
        if case % 2 == 1 {
            hits.retain(|hit| bucket_of(hit.diag) == if hit.s_off < len / 2 { 7 } else { 3 });
        }
        let chunks = [(len, hits)];
        for parts in [0, 1, 2, 3, 8] {
            for cells in [0, 1, 3, 40] {
                let mut worker = DiagHashTable::new(0);
                worker.begin_spec();
                let got = search_with(&mut worker, &chunks, Some((120, ROOMY.1)), parts);
                let found = worker.hand_over(false);
                let HandOver::Searched(searched) = &found else {
                    panic!("a chunk that asks");
                };
                let buckets = histories(searched.chunks());
                let at = format!("case {case}, {parts} partitions, {cells} old cells");
                assert!(buckets.iter().all(|b| b.notes.is_empty()), "{at}");
                assert_eq!(
                    dropped_in(searched.chunks(), &mut NO_CELLS.clone()),
                    [true],
                    "{at}"
                );
                let reach = buckets.iter().map(|b| b.reach).max().unwrap_or(0);
                let mut ncbi = DiagHashTable::new(0);
                for k in 0..cells {
                    for bucket in [3, 7] {
                        one_hit(&mut ncbi, hit(bucket + 512 * k, 100 + 10 * k, 2000));
                    }
                }
                let mut dto = 0;
                advance_diag_table_offset(&mut dto, 0, 3000, false, &mut [], &mut [], &mut ncbi);
                let mut check = OrdinalCheck::new(0);
                check.lengths = ChainLengths::of_table(&ncbi);
                let want = search(&mut ncbi, &chunks);
                match settle(&mut check, found, &chunks, (&got, &want), &ncbi) {
                    Settled::Passed => {
                        assert!(reach <= cells as u32, "{at}");
                        passed += 1;
                    }
                    settled @ (Settled::Scanned | Settled::Again) => {
                        assert!(reach > cells as u32, "{at}");
                        scanned += usize::from(settled == Settled::Scanned);
                        again += usize::from(settled == Settled::Again);
                    }
                    settled => panic!("{at}: {settled:?} without notes"),
                }
            }
        }
    }
    eprintln!("passed {passed}, scanned again {scanned}, searched again {again}");
    assert!(passed > 0 && scanned > 0 && again > 0);
}

/// A bucket whose reach is at most the cells that the stretch's earlier chunks made there leaves no note
/// and takes none of the room or of the letters; one with a larger reach has notes, which say how many
/// cells they take the one-thread chain to have. A new stretch knows of no cells. Where the one-thread
/// chain has fewer, as after the table was emptied, the second scan tells.
#[test]
fn a_reach_that_earlier_chunks_of_the_stretch_cover_leaves_no_note() {
    // `n` diagonals of bucket 7 whose alignments hold the run open, then a hit past them all but the
    // first, which has a choice among `n - 1` cells, and a rejected one.
    let chunk = |n: i32| -> Chunk {
        let diag = |k: i32| 7 + 512 * k;
        let mut hits = vec![hit(diag(0), 100, 3000)];
        hits.extend((1..n).map(|k| hit(diag(k), 110 + k, 400)));
        hits.extend([hit(diag(n), 500, 900), hit(diag(n), 600, 900)]);
        (4000, hits)
    };
    let mut worker = DiagHashTable::new(0);
    worker.begin_spec();
    worker.spec_stretch_begin();
    let mut dto = 0;
    let mut notes = Vec::new();
    for (at, n) in [6, 6, 4, 9, 9, 6].into_iter().enumerate() {
        if at == 5 {
            worker.spec_stretch_begin();
        }
        worker.spec_chunk_begin(4000);
        allow(&mut worker, ROOMY);
        for hit in chunk(n).1 {
            one_hit(&mut worker, hit);
        }
        let left = spend_left(&worker).expect("no chunk drops its notes");
        advance_diag_table_offset(&mut dto, 0, 4000, false, &mut [], &mut [], &mut worker);
        let HandOver::Searched(found) = worker.hand_over(false) else {
            panic!("a chunk that asks");
        };
        let [b] = histories(found.chunks())[..] else {
            panic!("one bucket");
        };
        assert_eq!((b.made, b.reach), (n as u32, n as u32), "chunk {at}");
        assert_eq!(
            left.0 == ROOMY.0,
            b.notes.is_empty(),
            "chunk {at}: the room"
        );
        // The word, then the first `RUN` with the cells taken for sure.
        notes.push(b.notes.get(2).copied());
    }
    assert_eq!(notes, [Some(0), None, None, Some(6), None, Some(0)]);

    // The partitions of a split stage know of the cells too.
    for parts in [0, 2, 8] {
        search_with(&mut worker, &[chunk(6), chunk(6)], Some(ROOMY), parts);
        let HandOver::Searched(found) = worker.hand_over(false) else {
            panic!("a chunk that asks");
        };
        let notes: Vec<_> = (histories(found.chunks()).iter())
            .map(|b| b.notes.is_empty())
            .collect();
        assert_eq!(notes, [false, true], "{parts} partitions");
    }

    for (emptied, expected) in [(false, Settled::Replayed), (true, Settled::Scanned)] {
        let chunks = [chunk(6), chunk(6), chunk(9)];
        let got = search_with(&mut worker, &chunks, Some(ROOMY), 0);
        let found = worker.hand_over(false);
        let mut ncbi = DiagHashTable::new(0);
        if emptied {
            ncbi.offset = i32::MAX / 4 - 2000;
        }
        let mut check = OrdinalCheck::new(0);
        check.lengths = ChainLengths::of_table(&ncbi);
        let want = search(&mut ncbi, &chunks);
        let settled = settle(&mut check, found, &chunks, (&got, &want), &ncbi);
        assert_eq!(settled, expected, "emptied: {emptied}");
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
    let (mut later, mut hits_in_a_run, mut again, mut repaired) = (0, 0, 0, 0);
    // (Few sequences here have other decisions than one thread's: the chains are long after some.)
    for _pass in 0..200 {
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
                    let got = search(worker, &chunks);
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
                    let want = search(&mut ncbi, chunks);
                    let made = inserted(got);
                    assert_eq!(made, inserted(&want), "a sequence that passes");
                    hits_in_a_run += usize::from(made.iter().flatten().any(|&made| made));
                    resets_in_a_run += usize::from(ncbi.offset < before);
                }
                let (chunks, got) = &searched[ordinal - first];
                let want = search(&mut ncbi, chunks);
                let check = &mut *handed_over.check();
                let settled = settle(check, found, chunks, (got, &want), &ncbi);
                again += usize::from(settled == Settled::Again);
                repaired += usize::from(settled == Settled::Repaired);
                handed_over.done(ordinal);
                next = ordinal + 1;
            }
            assert_eq!(next, ordinal, "every sequence was handed over");
        }
    }
    eprintln!(
        "records after a run {after_a_run}, blocks that end with one {only_a_run}, emptied in one \
         {resets_in_a_run}, kept in one {later}, with a hit in one {hits_in_a_run}, repaired \
         {repaired}, searched again {again}"
    );
    for reached in [
        after_a_run,
        only_a_run,
        resets_in_a_run,
        later,
        hits_in_a_run,
        repaired,
        again,
    ] {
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
    let (mut quiet, mut repaired) = (0, 0);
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
            got.extend(search(&mut chunk_table, chunk));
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
            let want = search(&mut ncbi, &chunks);
            // (Three chunks without a hit pass, and would wait for the next record.)
            let found = if asks {
                worker.hand_over_kept(false, true).expect("it is kept")
            } else {
                worker.hand_over(false)
            };
            assert!(matches!(&found, HandOver::Searched(found) if chunks_in(found) == 3));
            let decisions = (&got[..], &want[..]);
            let check = &mut *handed_over.check();
            settle(check, found, &chunks, decisions, &ncbi);
        } else {
            taken += 1;
            let mut check = worker.take_over(ordinal).expect("it is the next sequence");
            let mut searched_again = false;
            for ((chunk, got), found) in chunks.chunks(1).zip(got.chunks(1)).zip(found) {
                let want = search(&mut ncbi, chunk);
                match settle(&mut check, found, chunk, (got, &want), &ncbi) {
                    Settled::Again | Settled::AgainAlike => {
                        again += 1;
                        searched_again = true;
                    }
                    settled => {
                        stand_after_again += usize::from(searched_again);
                        repaired += usize::from(settled == Settled::Repaired);
                    }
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
        "took over {taken}, waited {waited}, chunks repaired {repaired}, searched again {again}, \
         chunks after one that stand {stand_after_again}, chunks without a hit {quiet}"
    );
    for reached in [taken, waited, repaired, again, stand_after_again, quiet] {
        assert!(reached > 0);
    }
}
