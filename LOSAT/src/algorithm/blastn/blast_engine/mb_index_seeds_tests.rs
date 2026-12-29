use super::*;

#[test]
fn a_chunks_number_counts_ncbis_chunk_offsets() {
    let step = MAX_DBSEQ_LEN - 100;
    assert_eq!(chunk_number(0, 100), 0);
    assert_eq!(chunk_number(step, 100), 1);
    assert_eq!(chunk_number(2 * step, 100), 2);
    // An overlap whose step is not a whole byte: each offset rounds down to one.
    let step = MAX_DBSEQ_LEN - 101;
    assert_eq!(chunk_number(step - step % 4, 101), 1);
    let next = step - step % 4 + step;
    assert_eq!(chunk_number(next - next % 4, 101), 2);
}

#[test]
fn the_diagonal_hash_keeps_ncbis_entries() {
    let mut hash = IrHash::new();
    let d1 = 0x1000_0000u32 + 5;
    let d2 = d1 + IR_HASH_SIZE;
    // An empty key gives its first entry.
    let e = hash.locate(d1);
    assert_eq!((e.diag, e.qend), (0, 0));
    e.diag = d1;
    e.qend = 10;
    // Another diagonal of the key: a new entry after the first.
    let e = hash.locate(d2);
    assert_eq!((e.diag, e.qend), (d2, 0));
    e.qend = 20;
    assert_eq!(hash.pool.len(), 1);
    // Found after the first: its values move to the first entry.
    let e = hash.locate(d2);
    assert_eq!((e.diag, e.qend), (d2, 20));
    let key = (d1 % IR_HASH_SIZE) as usize;
    assert_eq!((hash.heads[key].diag, hash.heads[key].qend), (d2, 20));
    assert_eq!((hash.pool[0].diag, hash.pool[0].qend), (d1, 10));
    let e = hash.locate(d1);
    assert_eq!((e.diag, e.qend), (d1, 10));
    assert_eq!(hash.pool.len(), 1);
    // A first entry whose end is 0 is taken by any diagonal of its key.
    let d3 = 0x1000_0000u32 + 6;
    let e = hash.locate(d3);
    assert_eq!((e.diag, e.qend), (0, 0));
    hash.clear();
    assert_eq!(hash.heads[key].next, 0);
    assert_eq!((hash.heads[key].diag, hash.heads[key].qend), (0, 0));
    assert!(hash.pool.is_empty() && hash.used.is_empty());
}

#[test]
fn the_lookup_segments_are_the_unmasked_intervals_of_valid_contexts() {
    let context = |query_offset, len, masks: &[(usize, usize)]| QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset,
        len,
        masks: masks
            .iter()
            .map(|&(start, end)| crate::utils::dust::MaskedInterval { start, end })
            .collect(),
    };
    let contexts = [
        context(0, 50, &[(10, 20)]),
        context(51, 50, &[]),
        context(102, 30, &[(0, 30)]),
        context(133, 20, &[(15, 20)]),
    ];
    assert_eq!(
        lookup_segments(&contexts, &[true, false, true, true]),
        [(0, 10), (20, 50), (133, 148)]
    );
}

/// The seeds that `seeds` (left end in the sequence, query offset) give the hard chunks of a
/// sequence of `length` letters with the hard ranges `ranges`: each chunk's offset, residual,
/// length and seeds (query offset, offset in the chunk).
fn placed(
    length: usize,
    ranges: &[(i32, i32)],
    seeds: &[(usize, u32)],
) -> Vec<(usize, usize, usize, Vec<(u32, u32)>)> {
    let mut hard = HardSeeds::chunks_of(length, ranges, 100, 0);
    for &(start, q_off) in seeds {
        hard.place(Seed { q_off, s_off: 0 }, start, ranges);
    }
    hard.chunks
        .iter()
        .map(|chunk| {
            (
                chunk.offset,
                chunk.residual,
                chunk.length,
                chunk
                    .seeds
                    .iter()
                    .map(|seed| (seed.q_off, seed.s_off))
                    .collect(),
            )
        })
        .collect()
}

/// Each seed goes to the range that holds its left end, in the order given; a range after a mask
/// starts a chunk at a whole byte before it; a seed at a masked letter is not placed.
#[test]
fn a_seed_goes_to_the_range_that_holds_it() {
    // Masks [100, 150) and [210, 230).
    let ranges = [(0, 100), (150, 210), (230, 1000)];
    let got = placed(
        1000,
        &ranges,
        &[(60, 5), (180, 9), (110, 0), (150, 3), (999, 1), (40, 2)],
    );
    assert_eq!(
        got,
        vec![
            (0, 0, 100, vec![(5, 60), (2, 40)]),
            (148, 2, 62, vec![(9, 32), (3, 2)]),
            (228, 2, 772, vec![(1, 771)]),
        ]
    );
}

/// Each seed of a range over `MAX_DBSEQ_LEN` letters goes to the last chunk that starts at or
/// before it, its overlap with the chunk before included, as the index places it.
#[test]
fn a_long_range_places_a_seed_in_the_later_chunk() {
    let step = MAX_DBSEQ_LEN - 100;
    let length = MAX_DBSEQ_LEN + 1000;
    let ranges = [(0, 40), (64, length as i32)];
    let got = placed(length, &ranges, &[(64 + step - 10, 0), (64 + step + 10, 1)]);
    assert_eq!(
        got,
        vec![
            (0, 0, 40, vec![]),
            (64, 0, MAX_DBSEQ_LEN, vec![(0, (step - 10) as u32)]),
            (64 + step, 0, length - 64 - step, vec![(1, 10)]),
        ]
    );
}

/// The chunk loop's chunk finds its seeds by offset, residual and length; chunks of hard ranges of
/// no letters at one place hold none.
#[test]
fn a_hard_chunk_finds_its_seeds() {
    // Masks [0, 9), [9, 9) and [9, 20): two empty ranges at 9.
    let ranges = [(0, 0), (9, 9), (9, 9), (20, 300)];
    let mut hard = HardSeeds::chunks_of(300, &ranges, 100, 3);
    hard.word_size = 28;
    hard.place(Seed { q_off: 7, s_off: 0 }, 30, &ranges);
    let offsets: Vec<_> = hard
        .chunks
        .iter()
        .map(|chunk| (chunk.offset, chunk.residual, chunk.length))
        .collect();
    assert_eq!(offsets, vec![(0, 0, 0), (8, 1, 1), (8, 1, 1), (20, 0, 280)]);
    assert!(hard.chunk(8, 1, 1).is_none());
    let (seeds, word_size, at) = hard.chunk(20, 0, 280).unwrap();
    assert_eq!((word_size, at), (28, 3));
    assert_eq!(
        seeds,
        &[Seed {
            q_off: 7,
            s_off: 10
        }][..]
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
/// The refusal of the first sequence is kept whatever the order of the threads, and where a negative
/// length stopped the scan of the database only one of a sequence before that place counts; a
/// refused volume comes before its sequences.
#[test]
fn a_refusal_of_a_sequence_after_the_scans_stop_does_not_count() {
    let noted = |order: &[(u32, usize, &str)], stopped_at: Option<u32>| {
        let mut refusals = Refusals::default();
        for &(ordinal, at, what) in order {
            refusals.note_sequence(ordinal, at, what.to_string());
        }
        refusals.stopped_at = stopped_at;
        refusals
    };
    let orders = [
        [(70, 1, "c"), (7, 0, "b"), (7, 0, "a")],
        [(7, 0, "a"), (70, 1, "c"), (7, 0, "b")],
    ];
    for order in &orders {
        for (end, first) in [
            (None, Some("a")),
            (Some(6), None),
            (Some(7), None),
            (Some(8), Some("a")),
        ] {
            let refusals = noted(order, end);
            assert_eq!(refusals.first(None).as_deref(), first, "stopped at {end:?}");
        }
    }
    for (volume, first) in [(0, "volume"), (1, "volume"), (2, "c")] {
        let volume = Some((volume, "volume".to_string()));
        let refusals = noted(&[(70, 1, "c")], None);
        assert_eq!(refusals.first(volume.clone()).as_deref(), Some(first));
        let refusals = noted(&[(70, 1, "c")], Some(70));
        assert_eq!(refusals.first(volume).as_deref(), Some("volume"));
    }
}

/// An index of `volumes` (path and number of sequences), each with an index.
fn loaded(old_style: bool, volumes: &[(&std::path::Path, u32)]) -> LoadedIndex {
    let mut start_oid = 0;
    let volumes = volumes
        .iter()
        .map(|&(path, n_oids)| {
            let volume = crate::dbindex::search::IndexedVolume {
                path: crate::utils::os_bytes::path_bytes(path).into_owned(),
                start_oid,
                n_oids,
                has_index: true,
            };
            start_oid += n_oids;
            volume
        })
        .collect();
    LoadedIndex::new(old_style, volumes)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/dbindex/dbindex.cpp:413-433
/// The search of a new-style index ends before the first sequence of the volume whose load throws
/// (volume 1: version 7, a header's Nmer length word of 16), and no later volume is read (volume
/// 2: no file).
#[test]
fn a_new_style_volume_that_does_not_load_ends_the_search_at_its_first_sequence() {
    let mut options = crate::dbindex::Options::default_options();
    options.hkey_width = 8;
    let letters = crate::dbindex::test_letters(300, 7);
    let fasta = format!(
        ">s1\n{letters}\n>s2\n{}\n",
        crate::dbindex::test_letters(120, 11)
    );
    let (_dir, good) = crate::dbindex::test_volume("nidx", &fasta, &options);
    let bad = good.with_file_name("bad.idx");
    let missing = good.with_file_name("missing.idx");
    let query: Vec<u8> = letters
        .bytes()
        .map(|letter| b"ACGT".iter().position(|&base| base == letter).unwrap() as u8)
        .collect();
    let contexts = [QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 0,
        len: query.len(),
        masks: Vec::new(),
    }];
    let search_options = SearchOptions {
        word_size: 28,
        two_hits: 0,
    };
    for (at, word, what) in [
        (0, 7u32, b"wrong index version".as_slice()),
        (16, 16, b"index header validation failed"),
    ] {
        let mut bytes = std::fs::read(&good).unwrap();
        bytes[at..at + 4].copy_from_slice(&word.to_le_bytes());
        std::fs::write(&bad, bytes).unwrap();
        let index = loaded(false, &[(&good, 2), (&bad, 2), (&missing, 2)]);
        let mut seeds = IndexSeeds::new(
            &index,
            OidMap::unrestricted(),
            &query,
            &contexts,
            &[true],
            search_options,
            None,
            index.next_search(),
            6,
            crate::utils::stop::Stop::NONE,
        );
        assert_eq!(seeds.end(), u32::MAX);
        seeds.search_volumes(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
        assert_eq!(seeds.end(), 2);
        let thrown = seeds.failure().expect("volume 1 does not load");
        assert!(thrown.get_msg().starts_with(what));
        assert!(seeds.has_seeds(0));
        assert!((2..6).all(|ordinal| !seeds.has_seeds(ordinal)));
        assert!(seeds.check("BLASTN").is_ok());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1059-1065
/// A later search of an old-style index of fewer sequences than the database throws at the first
/// sequence past the index; a first one, one of a whole index and one of a new-style index do not.
#[test]
fn a_later_search_of_a_short_old_style_index_throws_past_its_sequences() {
    let path = std::path::Path::new("o.00.idx");
    let end = |old_style: bool, sequences: u32, search: u32, num_seqs: u32| {
        let index = loaded(old_style, &[(path, sequences)]);
        null_results(&index, OidMap::unrestricted(), search, num_seqs).map(|(end, _)| end)
    };
    assert_eq!(end(true, 3, 2, 6), Some(3));
    assert_eq!(end(true, 3, u32::MAX, 6), Some(3));
    for (old_style, sequences, search) in [(true, 3, 0), (true, 3, 1), (true, 6, 2), (false, 3, 2)]
    {
        assert_eq!(end(old_style, sequences, search, 6), None);
    }
    let index = loaded(true, &[(path, 3)]);
    assert_eq!([index.next_search(), index.next_search()], [1, 2]);
}

/// LOSAT refuses a new-style volume that ends inside its sections where the search reaches it, before
/// the exception of a later volume (version 7); a search with no sequence of the volume does not
/// read it.
#[test]
fn a_new_style_volume_that_losat_does_not_read_is_refused_where_the_search_reaches_it() {
    let mut options = crate::dbindex::Options::default_options();
    options.hkey_width = 8;
    let letters = crate::dbindex::test_letters(300, 7);
    let fasta = format!(">s1\n{letters}\n>s2\n{letters}\n");
    let (_dir, good) = crate::dbindex::test_volume("nrefused", &fasta, &options);
    let [cut, bad] = ["cut.idx", "bad.idx"].map(|name| good.with_file_name(name));
    let mut bytes = std::fs::read(&good).unwrap();
    std::fs::write(&cut, &bytes[..bytes.len() / 2]).unwrap();
    bytes[..4].copy_from_slice(&7u32.to_le_bytes());
    std::fs::write(&bad, bytes).unwrap();
    let index = loaded(false, &[(&cut, 2), (&bad, 2)]);
    let query: Vec<u8> = letters
        .bytes()
        .map(|letter| b"ACGT".iter().position(|&base| base == letter).unwrap() as u8)
        .collect();
    let contexts = [QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 0,
        len: query.len(),
        masks: Vec::new(),
    }];
    let search_options = SearchOptions {
        word_size: 28,
        two_hits: 0,
    };
    let second_volume = crate::seqdb::filter::OidFilter::new(vec![0b1100], 4);
    for (oids, num_seqs, end) in [
        (OidMap::unrestricted(), 4, 2),
        (OidMap::restricted(&second_volume), 2, 0),
    ] {
        let mut seeds = IndexSeeds::new(
            &index,
            oids,
            &query,
            &contexts,
            &[true],
            search_options,
            None,
            index.next_search(),
            num_seqs,
            crate::utils::stop::Stop::NONE,
        );
        seeds.search_volumes(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
        assert_eq!(seeds.end(), end);
        assert!((0..num_seqs).all(|ordinal| !seeds.has_seeds(ordinal)));
        let refusal = seeds.check("BLASTN").err().map(|error| error.to_string());
        assert_eq!(refusal.is_some(), end == 2, "{refusal:?}");
        if let Some(refusal) = refusal {
            assert!(
                refusal.contains(&format!(
                    "a MegaBLAST index volume that LOSAT does not read ({}: ",
                    cut.display()
                )),
                "{refusal}"
            );
        }
    }
}
