use super::*;
use crate::core::blast_encoding::encode_subject_ncbi2na_packed;
use crate::utils::threading::with_search_pool;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// `len` random letters: with `ambiguous`, N runs, IUPAC codes (upper and lower case) and lower
/// case bases among the bases; without, only `ACGT` and `acgt`.
fn letters(rng: &mut Rng, len: usize, ambiguous: bool) -> Vec<u8> {
    let mut seq = Vec::with_capacity(len);
    while seq.len() < len {
        match rng.below(if ambiguous { 10 } else { 4 }) {
            0 => seq.push(b"acgt"[rng.below(4) as usize]),
            4 => seq.extend(std::iter::repeat_n(b'N', 1 + rng.below(40) as usize)),
            5 => seq.push(b"RYKMSWBDHVNrykmswbdhvn"[rng.below(22) as usize]),
            _ => seq.push(b"ACGT"[rng.below(4) as usize]),
        }
    }
    seq.truncate(len);
    seq
}

fn records_of(seqs: &[Vec<u8>]) -> Vec<FastaRecord> {
    seqs.iter()
        .enumerate()
        .map(|(index, seq)| FastaRecord::new(format!("Subject_{}", index + 1), b"s", seq))
        .collect()
}

/// The subject sets of the tests: none; empty records only; every length from 1 to 9 (each
/// remainder of 4); random records (none, a few or hundreds to thousands of letters, half of
/// them with ambiguous letters, two of them empty); and one large record among small ones.
fn sets() -> Vec<Vec<FastaRecord>> {
    let mut rng = Rng(0x5eed_2026_1222_0b0e);
    let mut sets = vec![
        Vec::new(),
        records_of(&std::iter::repeat_n(Vec::new(), 5).collect::<Vec<_>>()),
        records_of(
            &(1..=9)
                .map(|len| letters(&mut rng, len, len % 2 == 1))
                .collect::<Vec<_>>(),
        ),
    ];
    let mut random: Vec<Vec<u8>> = (0..60)
        .map(|_| {
            let len = match rng.below(6) {
                0 => rng.below(3) as usize,
                1 => 3 + rng.below(40) as usize,
                _ => 100 + rng.below(3000) as usize,
            };
            let ambiguous = rng.below(2) == 0;
            letters(&mut rng, len, ambiguous)
        })
        .collect();
    random.insert(0, Vec::new());
    random.insert(30, Vec::new());
    sets.push(records_of(&random));
    let mut large: Vec<Vec<u8>> = (0..20)
        .map(|index| {
            let len = 1 + rng.below(500) as usize;
            letters(&mut rng, len, index % 3 == 0)
        })
        .collect();
    large.insert(7, letters(&mut rng, 300_001, true));
    sets.push(records_of(&large));
    sets
}

/// The ranges of a packed subject's letters for the `-ungapped` re-evaluation (`x_stored_letters`,
/// the database's decoder) are those of the record's letters, for every ncbi4na code.
#[test]
fn ranges_of_a_packed_subject_are_its_blastna_letters() {
    let mut rng = Rng(0x51ed_270b_9f3c_0a47);
    for len in [1usize, 3, 4, 5, 64, 1_001, 70_000] {
        for ambiguous in [false, true] {
            let mut seq = letters(&mut rng, len, ambiguous);
            if ambiguous && len > 100 {
                seq[40..56].copy_from_slice(b"-ACMGRSVTWYHKDBN");
            }
            let expected = crate::core::blast_encoding::encode_iupac_to_blastna(&seq);
            let store = PackedNucleotide::from_subject_letters(&seq).unwrap();
            let stored = x_stored_letters(&store);
            assert_eq!(stored.length(), len);
            let random = (0..200).map(|_| {
                let from = rng.below(len as u64) as usize;
                (from, from + rng.below((len - from) as u64 + 1) as usize)
            });
            for (from, to) in random.chain([(0, len)]) {
                let mut out = vec![0xee; to - from];
                stored.blastna_into(from, to, &mut out).unwrap();
                assert!(out == expected[from..to], "{from}..{to} of {len}");
            }
        }
    }
}

/// The pieces are all the records once and in order, each with a buffer of its records' packed bytes,
/// which is not reallocated, and each record's place is where its bytes begin; they are at most
/// `8 * threads + 1`, and each but the last holds an eighth of a thread's share of the bytes, which
/// only its last record reaches.
#[test]
fn the_pieces_are_the_set_cut_by_its_bytes() {
    let of_lengths = |lengths: &[usize]| {
        records_of(
            &lengths
                .iter()
                .map(|&len| vec![b'A'; len])
                .collect::<Vec<_>>(),
        )
    };
    let with_long = |at: usize| {
        let mut lengths = vec![120; 1000];
        lengths.splice(at..at, [50_000, 70_000, 40_000]);
        of_lengths(&lengths)
    };
    let mut sets = sets();
    sets.push(of_lengths(&[120; 1000]));
    sets.extend([with_long(0), with_long(500), with_long(1000)]);
    let bytes = |record: &FastaRecord| subject_ncbi2na_packed_len(record.seq().len());
    for set in &sets {
        let total: usize = set.iter().map(bytes).sum();
        for threads in [1, 2, 3, 8, 16, 500] {
            let (pieces, places) = pieces(set, threads);
            assert!(pieces.len() <= 8 * threads + 1, "{threads} threads");
            let names = pieces.iter().flat_map(|piece| piece.records);
            assert!(names
                .map(std::ptr::from_ref)
                .eq(set.iter().map(std::ptr::from_ref)));
            assert_eq!(places.len(), set.len());
            let mut places = places.into_iter();
            let count = pieces.len();
            for (index, piece) in pieces.into_iter().enumerate() {
                let (last, before) = piece.records.split_last().expect("a piece has a record");
                let before: usize = before.iter().map(bytes).sum();
                let want = before + bytes(last);
                let mut start = 0;
                for record in piece.records {
                    assert_eq!(places.next(), Some((index, start)));
                    start += bytes(record);
                }
                let reaches = |bytes: usize| bytes > 0 && bytes * 8 * threads >= total;
                assert!(!reaches(before));
                assert!(reaches(want) || index + 1 == count);
                let (room, buffer) = (piece.letters.capacity(), piece.letters.as_ptr());
                assert!(room >= want);
                let letters = piece.pack(&|_| {});
                assert_eq!((letters.len(), letters.capacity()), (want, room));
                assert_eq!(letters.as_ptr(), buffer);
            }
        }
    }
}

/// The loop the run used before the switch: each record packed in turn on this thread.
fn serial(records: &[FastaRecord]) -> Vec<Vec<u8>> {
    records
        .iter()
        .map(|record| encode_subject_ncbi2na_packed(record.seq()))
        .collect()
}

/// The packed letters of each record of `packed`.
fn vectors(packed: &PackedRecords) -> Vec<Vec<u8>> {
    (0..packed.places.len())
        .map(|index| packed.get(index).to_vec())
        .collect()
}

/// At every thread count, with the switch on and off, the packed letters are the serial loop's,
/// record for record, in record order.
#[test]
fn pool_packing_equals_the_serial_loop() {
    let sets = sets();
    let wants: Vec<Vec<Vec<u8>>> = sets.iter().map(|set| serial(set)).collect();
    assert!(wants[3].iter().any(|packed| packed.is_empty()));
    let threads: &[usize] = if cfg!(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )) {
        &[1, 2, 3, 8]
    } else {
        &[1]
    };
    for &threads in threads {
        with_search_pool(threads, "blastn", |pool| {
            for (set, want) in sets.iter().zip(&wants) {
                assert_eq!(
                    &vectors(&x_pack_records(set, pool)),
                    want,
                    "{threads} threads"
                );
                assert_eq!(&vectors(&pack_records(set, pool, true, &|_| {})), want);
                assert_eq!(&vectors(&pack_records(set, pool, false, &|_| {})), want);
            }
            Ok(())
        })
        .unwrap();
    }
}

/// With the switch on, the records are packed on the threads of the search pool, and on more
/// than one of them: the probe called once per record sees a rayon worker of a
/// pool of three threads, and the records are spread over at least two workers. (Each probe call
/// waits until a second worker has called it; the first call that waits 10 s in vain ends all
/// waiting, so that the spread does not depend on the scheduler; a serial loop has no second
/// worker and fails after those 10 s.) With the switch off and on a pool of one thread, the
/// probe is never called. Only where the pool has threads: wasm32 without `wasm-threads` has
/// no second worker to find.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn packing_runs_on_the_pool_threads() {
    use std::collections::BTreeSet;
    use std::sync::atomic::{AtomicBool, AtomicUsize};
    use std::sync::Mutex;
    use std::time::{Duration, Instant};

    let sets = sets();
    let set = &sets[3];
    let want = serial(set);
    let calls = AtomicUsize::new(0);
    let workers = Mutex::new(BTreeSet::new());
    let in_pool_of_three = AtomicUsize::new(0);
    let gave_up = AtomicBool::new(false);
    let probe = |_: &FastaRecord| {
        calls.fetch_add(1, Ordering::SeqCst);
        if let Some(index) = rayon::current_thread_index() {
            workers.lock().unwrap().insert(index);
            if rayon::current_num_threads() == 3 {
                in_pool_of_three.fetch_add(1, Ordering::SeqCst);
            }
        }
        let start = Instant::now();
        while !gave_up.load(Ordering::SeqCst) && workers.lock().unwrap().len() < 2 {
            if start.elapsed() > Duration::from_secs(10) {
                gave_up.store(true, Ordering::SeqCst);
            }
            std::thread::yield_now();
        }
    };
    with_search_pool(3, "blastn", |pool| {
        assert_eq!(vectors(&pack_records(set, pool, true, &probe)), want);
        assert_eq!(calls.load(Ordering::SeqCst), set.len());
        assert_eq!(in_pool_of_three.load(Ordering::SeqCst), set.len());
        {
            let workers = workers.lock().unwrap();
            assert!(
                workers.len() >= 2 && workers.iter().all(|&index| index < 3),
                "workers {workers:?}"
            );
        }
        calls.store(0, Ordering::SeqCst);
        assert_eq!(vectors(&pack_records(set, pool, false, &probe)), want);
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        Ok(())
    })
    .unwrap();
    with_search_pool(1, "blastn", |pool| {
        assert_eq!(vectors(&pack_records(set, pool, true, &probe)), want);
        assert_eq!(calls.load(Ordering::SeqCst), 0);
        Ok(())
    })
    .unwrap();
}

/// A genome's file: seven chromosomes first, then 1,800 short sequences. Its first two chromosomes
/// are packed at the same time by two threads of a pool of three: the thread that packs the first
/// waits, 10 s at most, until the second is being packed. Pieces cut by the number of records, or
/// jobs of more than one piece, give both to one thread, and fail.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[test]
fn a_genomes_first_records_are_packed_on_several_threads() {
    use std::sync::atomic::AtomicBool;
    use std::time::{Duration, Instant};

    let mut rng = Rng(0x5eed_2026_1226_0423);
    let mut seqs: Vec<Vec<u8>> = (0..7)
        .map(|index| letters(&mut rng, 20_000 + index, index % 2 == 0))
        .collect();
    for _ in 0..1800 {
        let len = 1 + rng.below(60) as usize;
        seqs.push(letters(&mut rng, len, false));
    }
    let set = records_of(&seqs);
    let want = serial(&set);
    let second_began = AtomicBool::new(false);
    let together = AtomicBool::new(false);
    let probe = |record: &FastaRecord| {
        if std::ptr::eq(record, &set[1]) {
            second_began.store(true, Ordering::SeqCst);
        }
        if std::ptr::eq(record, &set[0]) {
            let start = Instant::now();
            while !second_began.load(Ordering::SeqCst) && start.elapsed() < Duration::from_secs(10)
            {
                std::thread::yield_now();
            }
            together.store(second_began.load(Ordering::SeqCst), Ordering::SeqCst);
        }
    };
    with_search_pool(3, "blastn", |pool| {
        assert_eq!(vectors(&pack_records(&set, pool, true, &probe)), want);
        Ok(())
    })
    .unwrap();
    assert!(together.into_inner(), "one thread packed both");
}

/// The database word counts of `limit_lookup` (library only) from the packed records are those from
/// the records' letters.
#[test]
fn the_word_counts_read_the_packed_records() {
    let sets = sets();
    let set = &sets[3];
    let query: Vec<u8> = set
        .iter()
        .flat_map(|record| record.seq())
        .copied()
        .collect();
    let query = crate::core::blast_encoding::encode_iupac_to_blastna(&query);
    let packed = with_search_pool(1, "blastn", |pool| Ok(x_pack_records(set, pool))).unwrap();
    let counts = |packed| {
        crate::algorithm::blastn::lookup::build_db_word_counts(
            &[&query],
            &[Vec::new()],
            set,
            11,
            28,
            30,
            query.len(),
            packed,
        )
    };
    let want = counts(None);
    assert!(want.iter().any(|&count| count != 0));
    assert!(counts(Some(&packed)) == want);
}

/// `x_record_blastna_pieces` gives the letters of each piece as the whole decode has them, with a
/// fence as its first and its last byte within the record, from the packed subject and from the
/// letters, on one thread and on a pool (pieces of several parts, `WORK_BASES`).
#[test]
fn a_record_in_pieces_has_the_whole_records_letters_there() {
    let mut rng = Rng(0x5eed_4a11);
    let long = 3 * WORK_BASES + 1_234;
    // One buffer for every decode: each takes the place of what it held.
    let mut got = Vec::with_capacity(long);
    for ambiguous in [false, true] {
        let seq = letters(&mut rng, long, ambiguous);
        let store = PackedNucleotide::from_subject_letters(&seq).expect("IUPAC letters");
        let whole = crate::core::blast_encoding::encode_iupac_to_blastna(&seq);
        let mut sets = vec![
            vec![(0, long)],
            vec![(0, 5), (7, 8), (4_001, 4_002), (long - 3, long)],
            vec![(3, 2 * WORK_BASES + 9), (2 * WORK_BASES + 30, long - 1)],
            // With the pad of 16 a part of the work ends at the last byte of a piece, and the next one
            // starts at the first byte of a piece.
            vec![
                (1_000, WORK_BASES + 880),
                (2 * WORK_BASES, 2 * WORK_BASES + 50),
            ],
        ];
        // short ranges at every remainder of a packed byte
        let mut at = 1;
        let mut short = Vec::new();
        while at + 200 < long {
            let to = at + 1 + rng.below(90) as usize;
            short.push((at, to));
            at = to + 2 + rng.below(3_000) as usize;
        }
        sets.push(short);
        for spans in sets {
            for pad in [16, 700, long] {
                let pieces = BasePieces::around(spans.iter().copied(), pad, long);
                for threads in [1, 4] {
                    with_search_pool(threads, "blastn", |pool| {
                        for (store, seq) in [(Some(&store), None), (None, Some(&seq[..]))] {
                            x_record_blastna_pieces(store, seq, long, &pieces, pool, &mut got);
                            assert!(got.len() == pieces.bases() && got.capacity() == long);
                            for &(from, to) in &spans {
                                let piece = pieces.piece_with(from, to).expect("a held span");
                                let (got, first) = pieces.letters(&got, piece);
                                let end = first + got.len();
                                let mut want = whole[first..end].to_vec();
                                if first > 0 {
                                    want[0] = FENCE_SENTRY;
                                }
                                if end < long {
                                    want[end - first - 1] = FENCE_SENTRY;
                                }
                                assert!(
                                    got == want,
                                    "{from}..{to}, {pad}, {threads} threads, {ambiguous}"
                                );
                                // The fences lie in the pad, never in a span.
                                assert!(first == 0 || first < from);
                                assert!(end == long || to < end);
                            }
                        }
                        Ok(())
                    })
                    .unwrap();
                }
            }
        }
    }
}
