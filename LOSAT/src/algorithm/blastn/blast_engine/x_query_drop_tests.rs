use super::*;
use crate::blastinput::fasta_reader::{read_queries, ReaderConfig};

/// Nine records (three batches of three), every second one packed, as `search_cli` stores them.
fn store() -> (Vec<FastaRecord>, Store) {
    let records: Vec<FastaRecord> = (0..9)
        .map(|index| {
            // Mostly ACGT (packed), a run of N and a lower-case stretch (kept beside the
            // codes).
            let mut letters: Vec<u8> = b"ACGTTGCAAGCTTCGAGATCCTAGGCATTACG"
                .iter()
                .cycle()
                .skip(index)
                .take(400 + 37 * index)
                .copied()
                .collect();
            letters[100..104].copy_from_slice(b"NNNN");
            letters[200..240].make_ascii_lowercase();
            FastaRecord::new(format!("Query_{index}"), b"title", &letters)
        })
        .collect();
    let mut held = records.clone();
    let mut packed = Vec::new();
    for (index, record) in held
        .iter_mut()
        .enumerate()
        .filter(|(index, _)| index % 2 == 1)
    {
        if let Some(store) = PackedLetters::pack(&record.sequence) {
            record.sequence = Vec::new();
            packed.push((index, store));
        }
    }
    assert!(!packed.is_empty(), "no record packed");
    (records, Store::new(held, packed))
}

/// The records of `text` as `read_queries` reads them, and how the reading ended.
fn read_all(text: &[u8], config: ReaderConfig) -> (Vec<FastaRecord>, String) {
    let records = read_queries(&mut FastaInputSource::from_bytes(text, config));
    (records.records, format!("{:?}", records.end))
}

/// The records of `text` read into parts of `part_bytes` and taken back out of their store in
/// batches of `batch` records (by a pool of `threads` threads), how the reading ended and the
/// number of parts.
fn through_parts(
    text: &[u8],
    config: ReaderConfig,
    part_bytes: usize,
    batch: usize,
    threads: usize,
) -> (Vec<FastaRecord>, String, usize) {
    let mut source = FastaInputSource::from_bytes(text, config);
    let (parts, end) = read_parts_of(&mut source, config.id_prefix, part_bytes);
    let count = parts.len();
    let store = Store::from_parts(parts, config.id_prefix, false);
    let total = store.lengths().len();
    let take = |pool: &SearchPool<'_>| -> anyhow::Result<Vec<FastaRecord>> {
        let mut records = Vec::new();
        for from in (0..total).step_by(batch.max(1)) {
            records.extend(store.take(from..(from + batch).min(total), pool)?);
        }
        Ok(records)
    };
    let records = if threads > 1 {
        crate::utils::threading::with_search_pool(threads, "blastn", take).expect("take")
    } else {
        take(&SearchPool::x_serial()).expect("take")
    };
    (records, format!("{end:?}"), count)
}

/// FASTA of `records` records: titles, `N` runs, lower case, a record without letters, one
/// without an id, ids of several forms (for `-parse_deflines`), then `tail`.
fn text(records: usize, tail: &[u8]) -> Vec<u8> {
    let mut text = Vec::new();
    for index in 0..records {
        match index % 7 {
            0 => text.extend_from_slice(b">\n"),
            1 => text.extend_from_slice(format!(">gi|{index}|ref|NC_{index}.1| t\n").as_bytes()),
            2 => text.extend_from_slice(format!(">lcl|q{index}\n").as_bytes()),
            _ => text.extend_from_slice(format!(">read{index} a title {index}\n").as_bytes()),
        }
        if index % 11 == 5 {
            continue;
        }
        let letters: Vec<u8> = b"ACGTTGCAAGCTTCGAGATCCTAGGCATTACG"
            .iter()
            .cycle()
            .skip(index)
            .take(20 + (index * 37) % 300)
            .copied()
            .collect();
        for line in letters.chunks(60) {
            text.extend_from_slice(line);
            text.push(b'\n');
        }
        if index % 9 == 4 {
            text.extend_from_slice(b"NNNNNNNNNNacgtacgtacgtnnnnACGT\n");
        }
    }
    text.extend_from_slice(tail);
    text
}

// The records read into parts and taken back out of their store are the reader's, with how the
// reading ended (the end, a blank-line `eEOF`, a reader error) and the reader's messages, also
// with the ids `-parse_deflines` reads, across parts and batches of any size, by one thread and
// the pool.
#[test]
#[cfg_attr(
    not(feature = "parallel"),
    ignore = "needs threads: a build without the parallel feature has none"
)]
fn records_read_into_parts_are_the_readers_records() {
    let plain = ReaderConfig::query("BLASTN", false, false);
    let parsed = plain.with_parse_deflines(true);
    // A record that the reader does not pack (a run on almost every letter) and that is long
    // enough to keep its own vector.
    let mut dense = b">dense runs\n".to_vec();
    for line in b"ARCYGKTMNSAW".repeat(6_000).chunks(70) {
        dense.extend_from_slice(line);
        dense.push(b'\n');
    }
    dense.extend_from_slice(b">after\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n");
    for (tail, ends) in [
        (dense.as_slice(), "Input"),
        (b"".as_slice(), "Input"),
        (b"\n; a comment\n\n".as_slice(), ""),
        (b">hyphen\nACGT-ACGT\n".as_slice(), "Input"),
        (b">bad\n%%%%%%%%%%%%%%%%\n".as_slice(), "Error"),
    ] {
        for config in [plain, parsed] {
            let text = text(400, tail);
            let (expected, end) = read_all(&text, config);
            assert!(end.starts_with(ends), "{end}");
            for part_bytes in [1, 700, 5_000, 1 << 20] {
                for (batch, threads) in [(1, 1), (37, 1), (64, 4), (500, 3)] {
                    let (records, got_end, parts) =
                        through_parts(&text, config, part_bytes, batch, threads);
                    assert_eq!(got_end, end);
                    assert_eq!(records, expected, "part_bytes {part_bytes} batch {batch}");
                    if tail == dense.as_slice() {
                        let long = &records[records.len() - 2];
                        assert!(long.sequence.len() >= OWN_LETTERS);
                        assert!(PackedLetters::pack(&long.sequence).is_none());
                    }
                    assert!(part_bytes >= 5_000 || parts > 5, "{parts} parts");
                }
            }
        }
    }
}

// The loop's batches taken out of the store are the records read, the packed letters made
// again (one thread and the pool).
#[test]
fn the_loop_takes_its_batches_with_their_letters() {
    let (records, held) = store();
    let serial = SearchPool::x_serial();
    for range in [0..3, 3..6, 6..9] {
        let batch = held.take(range.clone(), &serial).expect("take");
        assert_eq!(&batch[..], &records[range]);
    }
    assert!(held.take(9..10, &serial).is_err());
}

// `Store::from_parts` with `Keep::Listed` keeps only repeated earlier records from earlier
// batches (`repeated_earlier_in_parts`) and returns them to later batches via `earlier_records`.
#[test]
fn parts_store_keeps_repeated_earlier_records_across_batches() {
    use crate::blastinput::earlier_records::{EarlierRecords, Keep};
    let fasta = concat!(
        ">q1 first title\nACGTACGTACGTACGT\n",
        ">q2 unique title\nTTTTGGGGCCCCAAAA\n",
        ">q3 third title\nGCTAGCTAGCTAGCTA\n",
        ">q1 repeat in batch 2\nAAAA\n",
        ">q3 repeat in batch 2\nCCCC\n",
    );
    let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
    let (expected, _) = read_all(fasta.as_bytes(), config);
    let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
    let (parts, _) = read_parts_of(&mut source, config.id_prefix, 64);
    let listed = repeated_earlier_in_parts(&parts);
    assert_eq!(listed, vec![0, 2]);
    let store = Store::from_parts(parts, config.id_prefix, false)
        .with_earlier(Some(EarlierRecords::held(Keep::Listed(listed))));
    let serial = SearchPool::x_serial();
    let batch1 = store.take(0..3, &serial).expect("batch 1");
    assert_eq!(batch1, expected[0..3]);
    let batch2 = store.take(3..5, &serial).expect("batch 2");
    assert_eq!(batch2, expected[3..5]);
    // Records 0 and 2 were kept when batch 1 was taken; unique record 1 was not kept.
    let found = store
        .earlier_records(&[0, 1, 2])
        .expect("earlier enabled")
        .expect("ok");
    assert_eq!(found[0].as_ref(), Some(&expected[0]));
    assert!(found[1].is_none());
    assert_eq!(found[2].as_ref(), Some(&expected[2]));
}

// Line RG-XT item X7-6, fix round F4 of #1991 (review RR3-b, N3): a batch that the loop holds
// alone drops its records' letters after their encoding, with the switch, but those of the records
// at the positions `keep` (the queries that `-subject` records are found as,
// `SubjectFindRun::kept_letters`); a shared batch drops none.
#[test]
fn a_held_batch_keeps_the_letters_of_the_positions_kept_alone() {
    let (records, _) = store();
    let batch = &records[..3];
    for keep in [&[][..], &[1], &[0, 2]] {
        let mut held = batch.to_vec();
        BatchQueries::Held(&mut held, keep).after_encoding();
        for (at, (record, original)) in held.iter().zip(batch).enumerate() {
            let letters = if !on() || keep.contains(&at) {
                &original.sequence[..]
            } else {
                &[]
            };
            assert_eq!(record.sequence, letters, "keep {keep:?}, record {at}");
            assert_eq!(
                record.local_id, original.local_id,
                "keep {keep:?}, record {at}"
            );
        }
    }
    let mut shared = BatchQueries::Shared(batch);
    shared.after_encoding();
    assert!(shared
        .records()
        .iter()
        .zip(&records)
        .all(|(record, original)| record.sequence == original.sequence));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// BLASTN's stores of the records (`x_read_queries_packed`, the parts of `read_parts_of`) read the
/// queries ahead as `read_queries_ahead` does (`fasta_reader::read_queries_ahead_into`): a failed
/// read of the run's rank of a `gi` at a record of batch 2 waits for that batch, so batch 1's load
/// of the database's subjects makes the run's first read and fails, as NCBI's does; at a record of
/// batch 1 the batch makes it before its loads (line DBID item seqrank-batch-order, row
/// db.sre.bn.db.bo.pj.6: the parts' reading made the run's read itself and posted it there).
#[test]
fn the_stores_leave_the_rank_reads_of_their_records_to_the_batch_loop() {
    use crate::blastinput::fasta_reader::{read_queries_ahead, x_read_queries_packed};
    use crate::seqid::model::ParsedSeqId;
    use crate::seqid::rank::{enter, read_queries_before, GiRank, RankError, RunRank, SubjectRank};
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let gi = [ParsedSeqId::Gi(111)];
    let config = ReaderConfig::query("BLASTN", false, false).with_parse_deflines(true);
    // The records each reading keeps of `input`, read with the run's rank entered.
    let read = |reading: &str, input: &[u8]| {
        let mut source = FastaInputSource::from_bytes(input, config);
        match reading {
            "ahead" => read_queries_ahead(&mut source).records.len(),
            "packed" => x_read_queries_packed(&mut source).0.records.len(),
            _ => read_parts_of(&mut source, config.id_prefix, 64)
                .0
                .iter()
                .map(Part::len)
                .sum(),
        }
    };
    for reading in ["ahead", "packed", "parts"] {
        // The `gi` record is the second (batch 2: records 1..); its failed read ends the reading
        // at its data line (`eNoDefline`), after record 0.
        {
            let _run = enter(RunRank::new(prefer));
            let kept = read(
                reading,
                b">lcl|q1\nACGTACGT\n>gi|999|emb|X09998.1|\nACGTACGT\n",
            );
            assert_eq!(kept, 1, "{reading}");
            read_queries_before(1);
            assert_eq!(
                SubjectRank::at_load(&gi),
                Err(RankError(param)),
                "{reading}"
            );
        }
        // It is the first record: batch 1 reads it before its loads.
        {
            let _run = enter(RunRank::new(prefer));
            let kept = read(reading, b">gi|999|emb|X09998.1|\n\n>lcl|q1\nACGTACGT\n");
            assert_eq!(kept, 1, "{reading}");
            read_queries_before(1);
            assert_eq!(
                SubjectRank::at_load(&gi),
                Ok(SubjectRank::Ranked(crate::seqid::rank::Ranked::Last)),
                "{reading}"
            );
        }
    }
}
