use super::*;
use crate::algorithm::rps_search::prelim::sort_init_hsps_by_score;
use crate::seqdb::rps::RPS_BACKBONE_SIZE;
use crate::utils::random_tests::Random;

#[test]
fn the_table_is_the_power_of_two_past_the_concatenation_and_the_window() {
    assert_eq!(diag_array_length(5035, 40), 8192);
    assert_eq!(diag_array_length(1130, 40), 2048);
    assert_eq!(diag_array_length(984, 40), 1024);
    assert_eq!(diag_array_length(985, 40), 2048);
    assert_eq!(diag_array_length(1024, 0), 1024);
    // `Lc` 0 and below: 1 entry where the sum with the window is 1 or less, else the power
    // of 2 past the sum (`Lc` -2 and the window 40: 64).
    assert_eq!(diag_array_length(-2, 40), 64);
    assert_eq!(diag_array_length(-2, 0), 1);
    assert_eq!(diag_array_length(1, 0), 1);
}

/// A table and its rows, as the tests make them.
struct Fixture {
    rows: Vec<[i32; 28]>,
    cells: Vec<[i32; 4]>,
    overflow: Vec<i32>,
    pv: Vec<u64>,
}

impl Fixture {
    fn new(rows: Vec<[i32; 28]>, lists: &[(usize, Vec<i32>)]) -> Self {
        let mut fixture = Self {
            rows,
            cells: vec![[0; 4]; RPS_BACKBONE_SIZE + 1],
            overflow: Vec::new(),
            pv: vec![0; RPS_BACKBONE_SIZE / 64],
        };
        for (word, hits) in lists.iter().filter(|(_, hits)| !hits.is_empty()) {
            let mut cell = [hits.len() as i32, 0, 0, 0];
            if hits.len() <= 3 {
                cell[1..=hits.len()].copy_from_slice(hits);
            } else {
                cell[1] = hits[0];
                cell[2] = (fixture.overflow.len() * 4) as i32;
                fixture.overflow.extend_from_slice(&hits[1..]);
            }
            fixture.cells[*word] = cell;
            fixture.pv[word / 64] |= 1 << (word % 64);
        }
        fixture
    }

    fn table(&self) -> RpsTable<'_> {
        RpsTable {
            cells: &self.cells,
            overflow: &self.overflow,
            pv: &self.pv,
        }
    }

    fn params(&self, window: i32) -> RpsWordParams<'_> {
        RpsWordParams {
            rows: RpsRows {
                rows: &self.rows,
                length: self.rows.len(),
                past: None,
            },
            window,
            cutoff: 1,
            dropoff: 20,
            stop: Stop::NONE,
        }
    }
}

fn word_of(letter: usize) -> usize {
    (letter << 10) | (letter << 5) | letter
}

/// NCBI's word finder written plainly: scans of up to `max_hits` hits into buckets of 2,048 rows,
/// the whole diagonal table of `L` entries, each entry its two fields; and the number of scans.
fn ncbi_word_finder(
    params: &RpsWordParams<'_>,
    table: &RpsTable<'_>,
    concat_length: i32,
    max_hits: usize,
    subject: &[u8],
) -> (Vec<RpsInitHsp>, usize) {
    let mask = diag_array_length(concat_length, params.window) - 1;
    let mut diag = vec![(0i32, false); mask as usize + 1];
    let window = params.window;
    let mut out = Vec::new();
    let mut save = |q: i32, s: i32, data: BlastpUngappedData| {
        if data.score >= params.cutoff {
            out.push(RpsInitHsp {
                q_off: q,
                s_off: s,
                ungapped: data,
            });
        }
    };
    let list = |s: usize| -> Vec<i32> {
        let word = subject[s..s + 3]
            .iter()
            .fold(0, |word, &letter| (word << 5) | usize::from(letter));
        let cell = &table.cells[word];
        match cell[0] {
            n @ 0..=3 => cell[1..=n as usize].to_vec(),
            n => {
                let run = &table.overflow[cell[2] as usize / 4..][..n as usize - 1];
                [&cell[1..2], run].concat()
            }
        }
    };
    let words = subject.len().saturating_sub(2);
    let (mut s, mut scans) = (0, 0);
    while s < words {
        scans += 1;
        let mut buckets = vec![Vec::new(); params.rows.rows.len() / 2048 + 1];
        let mut total = 0;
        while s < words && list(s).len() <= max_hits - total {
            for entry in list(s) {
                buckets[(entry - 2) as usize / 2048].push((entry - 2, s as i32));
                total += 1;
            }
            s += 1;
        }
        for (q, s) in buckets.concat() {
            if window == 0 {
                let entry = &mut diag[((s - q) & mask) as usize];
                if s - (entry.0 - window) >= 0 {
                    let hit = pssm_extend_one_hit(&params.rows, subject, s, q, params.dropoff, 3);
                    save(q, s, hit.ungapped_data);
                    entry.0 = hit.s_last_off - 2 + window;
                }
                continue;
            }
            let entry = &mut diag[((q - s) & mask) as usize];
            if entry.1 {
                if s + window >= entry.0 {
                    *entry = (s + window, false);
                }
                continue;
            }
            let last_hit = entry.0 - window;
            if s - last_hit >= window {
                entry.0 = s + window;
            } else if s - last_hit >= 3 {
                let first_end = last_hit + 3;
                let hit =
                    pssm_extend_two_hit(&params.rows, subject, first_end, s, q, params.dropoff, 3);
                save(q, s, hit.ungapped_data);
                *entry = if hit.right_extend {
                    (hit.s_last_off - 2 + window, true)
                } else {
                    (s + window, false)
                };
            }
        }
    }
    sort_init_hsps_by_score(&mut out);
    (out, scans)
}

/// The ranges' initial HSPs, joined in their order and sorted; the ranges run in an order of their
/// own on two scratches.
fn by_ranges(
    params: &RpsWordParams<'_>,
    plan: &RpsScanPlan<'_>,
    query: usize,
    scratches: &mut [RpsWordScratch; 2],
    subject: &[u8],
    pair: bool,
) -> Vec<RpsInitHsp> {
    let mut found = vec![Vec::new(); plan.ranges];
    // Runs of three ranges in turn (a scratch goes on with the next range), the last run first.
    let mut order: Vec<usize> = (0..plan.ranges).collect();
    order.sort_by_key(|range| std::cmp::Reverse(range / 3));
    for range in order {
        let scratch = &mut scratches[range / 3 % 2];
        let at = (query, range);
        search_range_with(params, plan, at, scratch, subject, &mut found[range], pair);
    }
    let mut joined = found.concat();
    sort_init_hsps_by_score(&mut joined);
    joined
}

const SMALL: RpsRangeSizes = RpsRangeSizes {
    entries: 2_048,
    pass_hits: 50,
    scan_hits: 40_000,
    kept_words: 700,
    section_words: 90,
};

/// How the plan reads its query: one diagonal an entry (0), or several, in some ranges (1) or one (2).
fn kind(plan: &RpsScanPlan<'_>) -> usize {
    match () {
        _ if plan.shared && plan.ranges == 1 => 2,
        _ if plan.shared => 1,
        _ => 0,
    }
}

/// `num_rows` rows of profiles of 390 rows and their sentinels, with random scores of the letters 1
/// to 4, and the lists of their 64 words, each with a row in `1 / sparse` of the rows; every third
/// list not ascending with `shuffled`.
fn random_fixture(num_rows: usize, sparse: usize, shuffled: bool, random: &mut Random) -> Fixture {
    let mut rows = vec![[-4i32; 28]; num_rows];
    for (at, row) in rows.iter_mut().enumerate() {
        if at % 391 == 390 || at + 1 == num_rows {
            *row = [-32767; 28];
        } else {
            row[1..5].fill_with(|| random.below(11) - 4);
        }
    }
    let mut lists = Vec::new();
    for word in 0..64usize {
        let word_index = ((word >> 4) + 1) << 10 | ((word >> 2 & 3) + 1) << 5 | ((word & 3) + 1);
        let mut hits: Vec<i32> = (2..num_rows as i32 - 1)
            .filter(|_| random.below(sparse) == 0)
            .collect();
        if word == 5 {
            hits.truncate(3);
        }
        if shuffled && word % 3 == 0 {
            for at in (1..hits.len()).rev() {
                hits.swap(at, random.below(at + 1));
            }
        }
        lists.push((word_index, hits));
    }
    Fixture::new(rows, &lists)
}

/// `fixture` with every list ascending.
fn ascending(fixture: &Fixture) -> Fixture {
    let mut lists = Vec::new();
    for (word, cell) in fixture.cells.iter().enumerate().filter(|(_, c)| c[0] > 0) {
        let count = cell[0] as usize;
        let mut hits = if count <= 3 {
            cell[1..=count].to_vec()
        } else {
            [
                &cell[1..2],
                &fixture.overflow[cell[2] as usize / 4..][..count - 1],
            ]
            .concat()
        };
        hits.sort_unstable();
        lists.push((word, hits));
    }
    Fixture::new(fixture.rows.clone(), &lists)
}

// The proof of the module: the ranges of a query, searched in any order on scratches that others
// used, give the initial HSPs of NCBI's loop on its whole table, with both finders and both
// extensions of a pair, for volumes around the borders of buckets and ranges, queries of 1 to 7,000
// letters, an `Lc` of the rows, below and above them, scans that end inside the query, and lists in
// any order.
#[test]
fn the_ranges_give_the_initial_hsps_of_ncbis_loop() {
    let mut random = Random::lcg(20_261_231);
    let mut kinds = [0usize; 3];
    let mut cut = [0usize; 3];
    let mut scratches: [RpsWordScratch; 2] = Default::default();
    let mut query_number = 0;
    let mut hsps = 0;
    for (num_rows, sparse, lengths) in [
        (600usize, 20usize, &[1usize, 2, 3, 4, 300, 2_000, 7_000][..]),
        (2_047, 25, &[41, 700, 2_100]),
        (2_049, 25, &[41, 700, 2_100]),
        (6_100, 60, &[60, 2_050, 2_051, 2_600]),
        (30_000, 80, &[50, 2_900]),
        (32_768, 60, &[3, 300]),
        (32_770, 60, &[299, 700]),
        (65_400, 60, &[90, 130, 400]),
    ] {
        for shuffled in [false, true] {
            let file = random_fixture(num_rows, sparse, shuffled, &mut random);
            let sorted = ascending(&file);
            for &letters in lengths {
                let subject: Vec<u8> = (0..letters)
                    .map(|_| match random.below(40) {
                        0 => 20,
                        n => (n % 4) as u8 + 1,
                    })
                    .collect();
                for (window, concat_length) in [
                    (40, num_rows as i32),
                    (0, num_rows as i32),
                    (40, num_rows as i32 / 3),
                    (0, num_rows as i32 / 3),
                    (40, num_rows as i32 * 2 + 77),
                    (40, 5),
                ] {
                    let mut params = file.params(window);
                    params.rows.length = params.rows.rows.len().min(concat_length as usize);
                    for sizes in [RpsRangeSizes::SEARCH, SMALL] {
                        let max_hits = sizes.scan_hits;
                        let (ncbi, scans) = ncbi_word_finder(
                            &params,
                            &file.table(),
                            concat_length,
                            max_hits,
                            &subject,
                        );
                        hsps += ncbi.len();
                        let shape = RpsScanShape::new(num_rows, concat_length, window, sizes);
                        let plan = RpsScanPlan::new(shape, sorted.table(), file.table(), &subject);
                        assert!(plan.ranges <= shape.most_ranges(letters));
                        let kind = kind(&plan);
                        kinds[kind] += 1;
                        cut[kind] += usize::from(scans > 1);
                        // One of the two extensions (the test of `extend_pair` compares them).
                        query_number += 1;
                        let pair = random.next().is_multiple_of(2);
                        let at = query_number;
                        let found = by_ranges(&params, &plan, at, &mut scratches, &subject, pair);
                        assert!(
                            found == ncbi,
                            "{num_rows} rows, Lc {concat_length}, window {window}, \
                             {letters} letters, {sizes:?}, pair {pair}: {} HSPs, NCBI {}",
                            found.len(),
                            ncbi.len()
                        );
                    }
                }
            }
        }
    }
    assert!(kinds.iter().all(|&plans| plans > 20), "{kinds:?}");
    assert!(cut.iter().all(|&plans| plans > 10), "{cut:?}");
    assert!(hsps > 10_000, "{hsps}");
}

// The sizes of the search itself where they matter: a query past 65,536 letters (two segments of
// `RpsHits::query_offset`), whose diagonals share the entries of two ranges, with more than the
// 4,000,000 hits of one of NCBI's scans, and lists in any order.
#[test]
fn a_query_of_two_segments_and_two_scans_gives_the_hits_of_ncbis_loop() {
    let mut random = Random::lcg(20_270_101);
    let (num_rows, letters) = (65_600usize, 70_000usize);
    let file = random_fixture(num_rows, 1_000, true, &mut random);
    let sorted = ascending(&file);
    let subject: Vec<u8> = (0..letters).map(|_| random.below(4u8) + 1).collect();
    let mut scratches: [RpsWordScratch; 2] = Default::default();
    let (sizes, concat_length) = (RpsRangeSizes::SEARCH, num_rows as i32);
    for (query, window) in [(1, 40), (2, 0)] {
        let params = file.params(window);
        let (ncbi, scans) = ncbi_word_finder(
            &params,
            &file.table(),
            concat_length,
            sizes.scan_hits,
            &subject,
        );
        assert_eq!(scans, 2);
        assert!(ncbi.iter().any(|hsp| hsp.s_off > 1 << PLACE_BITS));
        let shape = RpsScanShape::new(num_rows, concat_length, window, sizes);
        let plan = RpsScanPlan::new(shape, sorted.table(), file.table(), &subject);
        assert!(plan.shared && plan.ranges == 2);
        let found = by_ranges(&params, &plan, query, &mut scratches, &subject, true);
        assert!(found == ncbi, "{} HSPs, NCBI {}", found.len(), ncbi.len());
    }
}

// Diagonals `L` apart share an entry (`(q - s) & mask`) across buckets: NCBI drops the pair of hits
// on the upper one where a hit of the lower one, read before, lies later in the query. A longer
// table (an `Lc` above the rows) keeps it. In one range of all entries, and in ranges of 2,048.
#[test]
fn diagonals_a_table_length_apart_share_an_entry_across_buckets() {
    let mut rows = vec![[3i32; 28]; 8_100];
    rows[8_099] = [-32767; 28];
    let lists = [
        (word_of(1), vec![12]),
        (word_of(3), vec![7_002]),
        (word_of(4), vec![7_007]),
    ];
    let fixture = Fixture::new(rows, &lists);
    // A A A on the diagonal 10 - 1,500; C C C and D D D on the one 8,192 above it.
    let mut query = vec![20u8; 1_600];
    query[1_500..1_503].fill(1);
    query[298..301].fill(3);
    query[303..306].fill(4);
    let params = fixture.params(40);
    let mut scratches = Default::default();
    let mut hits = |concat_length: i32, sizes: RpsRangeSizes| {
        let shape = RpsScanShape::new(8_100, concat_length, 40, sizes);
        let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), &query);
        let found = by_ranges(&params, &plan, 0, &mut scratches, &query, true);
        (shape.length, kind(&plan), found)
    };
    for (sizes, shared) in [(RpsRangeSizes::SEARCH, 2), (SMALL, 1)] {
        assert_eq!(hits(8_100, sizes), (8_192, shared, Vec::new()));
        let (length, kind, apart) = hits(8_200, sizes);
        assert_eq!((length, kind, apart.len()), (16_384, 0, 1));
        assert_eq!((apart[0].q_off, apart[0].s_off), (7_005, 303));
    }
}

// Past a scan of `L - 2,048` words, two hits of one entry can lie in one bucket of rows, where NCBI
// reads the upper diagonal's first when it is earlier in the query: the pair of hits B on the
// diagonal 6,132 is extended before A, at 2,036, takes the entry. Read by diagonals, A would hide it.
#[test]
fn a_long_scan_reads_a_shared_entry_in_the_order_of_the_buckets() {
    let mut rows = vec![[3i32; 28]; 6_200];
    rows[6_199] = [-32767; 28];
    let lists = [
        (word_of(1), vec![4_096 + 2]),
        (word_of(3), vec![6_133 + 2]),
        (word_of(4), vec![6_138 + 2]),
    ];
    let fixture = Fixture::new(rows, &lists);
    let mut query = vec![20u8; 2_070];
    query[1..4].fill(3);
    query[6..9].fill(4);
    query[2_060..2_063].fill(1);
    let mut params = fixture.params(40);
    params.rows.length = 4_000;
    let (ncbi, _) = ncbi_word_finder(&params, &fixture.table(), 4_000, 4_000_000, &query);
    assert_eq!((ncbi.len(), ncbi[0].s_off), (1, 6));
    for (sizes, shared) in [(RpsRangeSizes::SEARCH, 2), (SMALL, 1)] {
        let shape = RpsScanShape::new(6_200, 4_000, 40, sizes);
        let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), &query);
        assert_eq!((shape.length, kind(&plan)), (4_096, shared));
        let found = by_ranges(&params, &plan, 0, &mut Default::default(), &query, true);
        assert_eq!(found, ncbi);
    }
}

// Stale entries of earlier ranges read as no hit, also after NCBI's clear at a quarter of
// `INT4_MAX` (`RpsDiagTable::exit`), and a table of another window is a new one.
#[test]
fn a_used_table_gives_the_hits_of_a_fresh_one() {
    let mut random = Random::lcg(77);
    let fixture = random_fixture(5_000, 20, false, &mut random);
    let subjects: Vec<Vec<u8>> = [300usize, 900]
        .iter()
        .map(|&n| (0..n).map(|_| random.below(4u8) + 1).collect())
        .collect();
    let search = |scratch: &mut RpsWordScratch, window: i32, subject: &[u8]| {
        let shape = RpsScanShape::new(5_000, 5_000, window, RpsRangeSizes::SEARCH);
        let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), subject);
        assert_eq!(plan.ranges, 1);
        scratch.start_volume();
        let mut hits = Vec::new();
        let params = fixture.params(window);
        search_range(&params, &plan, (0, 0), scratch, subject, &mut hits);
        hits
    };
    let fresh = |window, subject: &[u8]| search(&mut RpsWordScratch::default(), window, subject);
    let (query, other) = (&subjects[0], &subjects[1]);
    let expected = fresh(40, query);
    assert!(expected.len() > 10);
    let mut scratch = RpsWordScratch::default();
    search(&mut scratch, 40, other);
    assert_eq!(search(&mut scratch, 40, query), expected);
    scratch.diag.offset = i32::MAX / 4 - 5;
    search(&mut scratch, 40, other);
    assert!(scratch.diag.offset >= i32::MAX / 4);
    assert_eq!(search(&mut scratch, 40, query), expected);
    assert_eq!(scratch.diag.offset, 43);
    assert!(scratch.diag.array.iter().all(|&entry| entry == 0));
    assert_eq!(search(&mut scratch, 40, query), expected);
    assert_eq!(search(&mut scratch, 0, query), fresh(0, query));
    assert_eq!(scratch.diag.window, 0);
}

// Once the caller asked to stop, a range leaves the rest of its hits, and its scratch has none of
// them and no list: the next range on it, or the same one again, gives what a fresh one gives. An
// entry with one diagonal (several ranges, whose list of words is kept) and with several (one range,
// whose hits wait for the end of NCBI's scan).
#[test]
fn a_stop_leaves_the_rest_of_a_range_and_a_sound_scratch() {
    use crate::utils::stop::StopSignal;
    let mut random = Random::lcg(20_270_102);
    let fixture = random_fixture(5_000, 20, false, &mut random);
    let subject: Vec<u8> = (0..600).map(|_| random.below(4u8) + 1).collect();
    for (window, concat_length) in [(40, 5_000), (0, 5_000), (40, 1_600), (0, 1_600)] {
        let shape = RpsScanShape::new(5_000, concat_length, window, SMALL);
        let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), &subject);
        assert_eq!(plan.ranges > 1, concat_length == 5_000);
        let search = |scratch: &mut RpsWordScratch, range: usize, signal: &Option<StopSignal>| {
            let mut params = fixture.params(window);
            params.rows.length = concat_length as usize;
            params.stop = Stop::of(signal);
            let mut hits = Vec::new();
            search_range(&params, &plan, (0, range), scratch, &subject, &mut hits);
            hits
        };
        let fresh = |range| search(&mut RpsWordScratch::default(), range, &None);
        let whole = fresh(0);
        for look in [1, 2, 4] {
            let mut scratch = RpsWordScratch::default();
            let part = search(&mut scratch, 0, &Some(StopSignal::at_look(look)));
            let name = format!("window {window}, Lc {concat_length}, look {look}");
            assert!(
                part.len() < whole.len() && whole.starts_with(&part),
                "{name}"
            );
            if plan.ranges > 1 {
                assert_eq!(search(&mut scratch, 1, &None), fresh(1), "{name}: next");
            }
            assert_eq!(search(&mut scratch, 0, &None), whole, "{name}: again");
        }
    }
}

// The entries of a range's table, not of the volume's: 65,536 at most.
#[test]
fn a_worker_holds_the_table_of_one_range() {
    let mut random = Random::lcg(5);
    let fixture = random_fixture(140_000, 800, false, &mut random);
    let subject: Vec<u8> = (0..9_000).map(|_| random.below(4u8) + 1).collect();
    let shape = RpsScanShape::new(140_000, 140_000, 40, RpsRangeSizes::SEARCH);
    let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), &subject);
    // 148,997 diagonals.
    assert_eq!((plan.ranges, plan.shared), (3, false));
    let mut scratches = Default::default();
    by_ranges(
        &fixture.params(40),
        &plan,
        0,
        &mut scratches,
        &subject,
        true,
    );
    assert_eq!(scratches[0].diag.array.len(), 65_536);
}

/// LOSAT_X_RPSPAIR: `x_pair::extend_pair` gives the initial HSPs of `pssm_extend_two_hit` (`=0`)
/// for the rows of a whole file and of an alias `Lc` below and above them (the row past the rows
/// too).
#[test]
fn extend_pair_gives_the_hits_of_the_general_extension() {
    use super::super::RpsPastRows;
    let mut random = Random::lcg(99);
    let num_rows = 40_000usize;
    let fixture = random_fixture(num_rows, 30, false, &mut random);
    let subject: Vec<u8> = (0..700).map(|_| random.below(4u8) + 1).collect();
    let past_row: [Option<i32>; 28] =
        std::array::from_fn(|letter| (!letter.is_multiple_of(3)).then_some(letter as i32 - 9));
    for concat_length in [40_000, 35_000, 40_002] {
        let past = RpsPastRows {
            row: &past_row,
            concat_length,
            overran: std::sync::atomic::AtomicBool::new(false),
        };
        let mut params = fixture.params(40);
        params.rows.length = num_rows.min(concat_length as usize);
        params.rows.past = (concat_length as usize > num_rows).then_some(&past);
        for sizes in [RpsRangeSizes::SEARCH, SMALL] {
            let shape = RpsScanShape::new(num_rows, concat_length, 40, sizes);
            let plan = RpsScanPlan::new(shape, fixture.table(), fixture.table(), &subject);
            let mut scratches = Default::default();
            let on = by_ranges(&params, &plan, 0, &mut scratches, &subject, true);
            let off = by_ranges(&params, &plan, 1, &mut scratches, &subject, false);
            assert!(!on.is_empty(), "Lc {concat_length}");
            assert_eq!(on, off, "Lc {concat_length}");
        }
    }
}
