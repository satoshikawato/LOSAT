use super::*;

fn record(letters: &[u8]) -> FastaRecord {
    FastaRecord::new("Subject_1", b"s", letters)
}

/// Letters that the reports must give back, with every byte value once.
fn sets() -> Vec<FastaRecord> {
    let every: Vec<u8> = (0..=255).collect();
    [
        &b"MKTAYIAKQRQISFVKSHFSRQ"[..],
        b"",
        b"M",
        b"O",
        b"OOOOOOOO",
        b"oMKo",
        b"MKOoLLOUJBZ*x-ACDE",
        b"mkTAyiAKoo",
        b"--O-A",
        &every,
        b"ACDEF",
    ]
    .into_iter()
    .map(record)
    .collect()
}

#[test]
fn coded_letters_give_back_every_letter_and_the_searched_residues() {
    let records = sets();
    let once = CodedOnce::of_records(true);
    let subjects = FastaSubjects::new(&records, &once);
    let lengths: Vec<usize> = subjects.lengths().collect();
    for (index, record) in records.iter().enumerate() {
        let upper = record.seq().to_ascii_uppercase();
        let letters = subjects.letters(index).unwrap();
        assert_eq!(letters.to_ascii(), upper);
        assert_eq!((letters.len(), lengths[index]), (upper.len(), upper.len()));
        assert_eq!(subjects.length(index), upper.len());
        let searched: Vec<u8> = (upper.iter())
            .map(|&letter| aa_char_to_ncbistdaa(if letter == b'O' { b'X' } else { letter }))
            .collect();
        assert_eq!(
            subjects.encoded()[index].aa_seq,
            [&[0], &searched[..], &[0]].concat()
        );
        let own: Vec<u8> = upper
            .iter()
            .map(|&letter| aa_char_to_ncbistdaa(letter))
            .collect();
        assert_eq!(letters.to_ncbistdaa(), own);
        assert_eq!(
            subjects.lowercase(index).collect::<Vec<_>>(),
            lowercase_runs(record.seq())
        );
        for start in 0..=upper.len().min(20) {
            for end in start..=upper.len().min(20) + 1 {
                let part = &upper[start..end.min(upper.len())];
                let within = letters.within(start, end);
                assert_eq!(within.to_ascii(), part);
                assert_eq!(within.has_o(), part.contains(&b'O'));
                assert_eq!(within.has_gap(), part.contains(&b'-'));
                let read: Vec<u8> = (0..part.len()).filter_map(|at| within.get(at)).collect();
                assert_eq!(read, part);
                assert_eq!(within.get(part.len()), None);
            }
        }
    }
    assert!(subjects.letters(records.len()).is_none());
}

#[test]
fn one_subject_reads_the_letters_of_its_place_in_the_set() {
    let records = sets();
    let once = CodedOnce::of_records(true);
    let subjects = FastaSubjects::new(&records, &once);
    for (index, record) in records.iter().enumerate() {
        let one = subjects.one(index);
        assert_eq!(one.records().len(), 1);
        assert_eq!(one.length(0), record.seq().len());
        assert_eq!(
            one.letters(0).unwrap().to_ascii(),
            record.seq().to_ascii_uppercase()
        );
        assert_eq!(
            one.lowercase(0).collect::<Vec<_>>(),
            lowercase_runs(record.seq())
        );
        assert_eq!(one.encoded()[0].aa_seq, subjects.encoded()[index].aa_seq);
        assert!(one.letters(1).is_none());
    }
}

#[test]
fn a_set_coded_on_a_pool_is_the_set_coded_in_order() {
    let records: Vec<FastaRecord> = (0..40).flat_map(|_| sets()).collect();
    let serial = CodedSubjects::of_records(&records, true);
    crate::utils::threading::with_search_pool(4, "blastp", |pool| {
        let once = CodedOnce::of_records(true);
        FastaSubjects::new(&records, &once).code_on(pool);
        let coded = once.coded.get().unwrap();
        assert_eq!(coded.others, serial.others);
        assert_eq!(coded.lowercase, serial.lowercase);
        let residues = |coded: &CodedSubjects| -> Vec<Vec<u8>> {
            coded.encoded.iter().map(|one| one.aa_seq.clone()).collect()
        };
        assert_eq!(residues(coded), residues(&serial));
        Ok(())
    })
    .unwrap();
}

/// The records of `fasta` read by the command line's reader and by `read_subjects` with
/// `cut_subjects` (the library's), or the text of their errors.
#[allow(
    clippy::type_complexity,
    reason = "the two readers' own results, side by side"
)]
fn both_readers(
    fasta: &[u8],
    range: Option<&SequenceRange>,
    keep_case: bool,
) -> (
    Result<(Vec<FastaRecord>, CodedOnce, Placements), String>,
    Result<(Vec<FastaRecord>, Placements), String>,
) {
    use crate::blastinput::fasta_reader::{read_subjects, ReaderConfig};
    use crate::blastinput::seq_range::cut_subjects;
    let source =
        || FastaInputSource::from_bytes(fasta, ReaderConfig::subject("BLASTP", true, false));
    let mut messages = (Vec::new(), Vec::new());
    let coded = read_coded_subjects(&mut source(), range, keep_case, false, &mut |message| {
        messages.0.extend_from_slice(message);
        Ok(())
    });
    let whole = read_subjects(&mut source(), range, &mut |message| {
        messages.1.extend_from_slice(message);
        Ok(())
    })
    .map(|records| {
        match cut_subjects(&records, range).expect("no record starts past its end") {
            Some(cut) => cut,
            None => (records, Placements::default()),
        }
    });
    assert_eq!(messages.0, messages.1);
    (
        coded.map_err(|error| format!("{error:#}")),
        whole.map_err(|error| format!("{error:#}")),
    )
}

#[test]
fn records_coded_as_they_are_read_keep_no_letters_and_give_those_of_the_whole_records() {
    let fasta = b">a first\nMKTAYIOKQRooSFVK\n>b\nO\n>c\nOOOO\n>d last\nacdMKouJBZ*xLACDef\n";
    for range in [
        None,
        Some(SequenceRange { from: 1, to: 9 }),
        Some(SequenceRange { from: 1, to: 1 }),
    ] {
        for keep_case in [false, true] {
            let (coded, whole) = both_readers(fasta, range.as_ref(), keep_case);
            let ((records, once, placements), (cut, cut_placements)) =
                (coded.unwrap(), whole.unwrap());
            assert_eq!(placements.0, cut_placements.0);
            let subjects = FastaSubjects::new(&records, &once);
            assert_eq!(records.len(), 4);
            for (index, (record, cut)) in records.iter().zip(&cut).enumerate() {
                assert_eq!(record.sequence.capacity(), 0);
                assert_eq!(
                    (&record.local_id, &record.title),
                    (&cut.local_id, &cut.title)
                );
                assert_eq!(subjects.length(index), cut.seq().len());
                let letters = subjects.letters(index).unwrap().to_ascii();
                assert_eq!(letters, cut.seq().to_ascii_uppercase());
                if !keep_case {
                    continue;
                }
                let runs: Vec<_> = subjects.lowercase(index).collect();
                assert_eq!(runs, lowercase_runs(cut.seq()));
                // The whole record's letters stay for the masks that the rows show.
                let whole = record.source.as_ref().and_then(|one| one.uncut_letters());
                assert_eq!(whole.is_some(), range.is_some());
                assert!(whole.is_none_or(|whole| whole.ends_with(cut.seq())
                    || whole.windows(cut.seq().len()).any(|part| part == cut.seq())));
            }
        }
    }
}

#[test]
fn a_cut_record_keeps_its_whole_letters_only_where_a_report_reads_them() {
    use crate::blastinput::fasta_reader::ReaderConfig;
    let range = SequenceRange { from: 2, to: 5 };
    for (keep_case, archived) in [(false, false), (true, false), (false, true)] {
        let config = ReaderConfig::subject("BLASTP", true, false).with_parse_deflines(true);
        let mut source = FastaInputSource::from_bytes(b">lcl|a first\nMKTAYIAK\n", config);
        let warn = &mut |_: &[u8]| Ok(());
        let (records, ..) =
            read_coded_subjects(&mut source, Some(&range), keep_case, archived, warn).unwrap();
        let source = records[0].source.as_ref().expect("the record's ids");
        assert!(source.believed.is_some());
        assert_eq!((source.cut_from, source.uncut_length), (2, 8));
        let whole = (keep_case || archived).then_some(&b"MKTAYIAK"[..]);
        assert_eq!(source.uncut_letters(), whole);
    }
}

#[test]
fn a_range_past_a_records_end_stops_both_readers_with_one_error() {
    let fasta = b">a\nMKTAYIAK\n>b\nMK\n>c\nMKTAYIAK\n";
    let range = SequenceRange { from: 4, to: 6 };
    let (coded, whole) = both_readers(fasta, Some(&range), false);
    let error = coded.unwrap_err();
    assert!(error.contains("Invalid from coordinate"), "{error}");
    assert_eq!(error, whole.unwrap_err());
}

#[test]
fn gap_lines_and_a_long_records_buffer_are_read_as_the_whole_records_are() {
    // The gaps of `>?` lines, also inside lower-case letters, and a record long enough that the
    // reader does not keep its buffer (`SEQ_DATA_KEPT`), with short ones around it.
    let mut fasta = b">a gaps\nMKTo\n>?4\nayIAK\n>?3\n>b short\nmKV\n>c long\n".to_vec();
    for _ in 0..30_000 {
        fasta.extend_from_slice(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n");
    }
    fasta.extend_from_slice(b"wO\n>d empty\n>e last\nMKacdW\n");
    for keep_case in [false, true] {
        let (coded, whole) = both_readers(&fasta, None, keep_case);
        let ((records, once, _), (whole, _)) = (coded.unwrap(), whole.unwrap());
        let subjects = FastaSubjects::new(&records, &once);
        assert_eq!(whole[0].seq(), b"MKToxxxxayIAKXXX");
        assert_eq!(whole[2].seq().len(), 30_000 * 35 + 2);
        assert_eq!((records.len(), whole.len()), (5, 5));
        for (index, whole) in whole.iter().enumerate() {
            let letters = subjects.letters(index).unwrap().to_ascii();
            assert_eq!(letters, whole.seq().to_ascii_uppercase(), "{index}");
            if keep_case {
                let runs: Vec<_> = subjects.lowercase(index).collect();
                assert_eq!(runs, lowercase_runs(whole.seq()), "{index}");
            }
        }
    }
}

// Under `-parse_deflines` each result of a `-subject` set (the first with the whole set, a later
// one with its record alone) reads the set's parsed records and tabular ids, which are made once
// for the set: a result borrows its slice of one table, as 477,580 results of 20 queries and
// 23,879 records would otherwise hold 704 bytes and a heap piece each.
#[test]
fn the_parsed_records_and_ids_of_a_set_are_made_once_and_shared_by_its_results() {
    use crate::blastinput::fasta_reader::ReaderConfig;
    let config = ReaderConfig::subject("PSIBLAST", true, false).with_parse_deflines(true);
    let fasta = b">sp|P00042| a\nKLMNPQ\n>sp|P00043.1| b\nKLMNPQ\n>no_bar c\nKLMNPQ\n";
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records: Vec<FastaRecord> = (0..3)
        .map(|_| source.next_sequence(&mut |_| Ok(())).expect("a record"))
        .collect();
    let once = CodedOnce::of_records(false);
    let set = FastaSubjects::new(&records, &once);
    let whole = set.parsed(false);
    assert_eq!(whole.len(), 3);
    assert!(whole[0].is_some());
    for (index, record) in whole.iter().enumerate() {
        let own = set.one(index).parsed(false);
        assert_eq!(own.len(), 1);
        // The result's slot is the set's: one record, one `ParsedSubject`.
        assert!(std::ptr::eq(&own[0], record));
        assert!(std::ptr::eq(
            set.parsed(false)[index].as_ref().unwrap(),
            record.as_ref().unwrap()
        ));
    }
    // `-show_gis` shows other records: its own table.
    assert!(!std::ptr::eq(set.parsed(true).as_ptr(), whole.as_ptr()));
    // The ids: made once for the set's parsed records, a result's slice of them, and the first
    // record of its slice whose ids are refused, by its index among the result's.
    let made = std::cell::Cell::new(0);
    let make = |subjects: &[FastaRecord], parsed: &[_]| {
        made.set(made.get() + 1);
        assert_eq!((subjects.len(), parsed.len()), (3, 3));
        ParsedIds {
            ids: vec![None; 3],
            accessions: vec![None; 3],
            problems: vec![(1, "one"), (2, "two")],
        }
    };
    let all = set.parsed_ids((false, false), make);
    assert_eq!(all.problem, Some((1, "one")));
    let (first, second, third) = (
        set.one(0).parsed_ids((false, false), make),
        set.one(1).parsed_ids((false, false), make),
        set.one(2).parsed_ids((false, false), make),
    );
    assert_eq!(made.get(), 1);
    assert_eq!(
        (first.problem, second.problem, third.problem),
        (None, Some((0, "one")), Some((0, "two")))
    );
    assert!(std::ptr::eq(&second.ids[0], &all.ids[1]));
    assert!(std::ptr::eq(&third.accessions[0], &all.accessions[2]));
    // The other `-show_gis` makes its own.
    set.parsed_ids((true, false), make);
    assert_eq!(made.get(), 2);
}

// A program that shows every hit as its own sequence reads one table of records for its results
// and for their ids, not two (`own_parsed`, `parsed_ids`): a second table is a second parse and
// a second record of every subject in memory.
#[test]
fn the_ids_of_a_set_of_own_records_are_made_from_its_one_table() {
    use crate::blastinput::fasta_reader::ReaderConfig;
    let config = ReaderConfig::subject("BLASTP", true, false).with_parse_deflines(true);
    let fasta = b">sp|P00042| a\nKLMNPQ\n>sp|P00043.1| b\nKLMNPQ\n";
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records: Vec<FastaRecord> = (0..2)
        .map(|_| source.next_sequence(&mut |_| Ok(())).expect("a record"))
        .collect();
    let once = CodedOnce::of_records(false);
    let set = FastaSubjects::new(&records, &once);
    let table = set.own_parsed(false);
    assert!(table
        .iter()
        .all(|record| record.as_ref().unwrap().own_record().is_some()));
    let seen = std::cell::Cell::new(None);
    let make = |_: &[FastaRecord], parsed: &[Option<Arc<ParsedSubject>>]| {
        seen.set(Some(parsed.as_ptr()));
        assert!(Arc::ptr_eq(
            parsed[1].as_ref().unwrap(),
            table[1].as_ref().unwrap()
        ));
        ParsedIds {
            ids: vec![None; 2],
            accessions: vec![None; 2],
            problems: vec![],
        }
    };
    set.parsed_ids((false, true), make);
    assert_eq!(seen.get(), Some(table.as_ptr()));
    // The other kind of table is another one, made only where a program reads it.
    assert!(!std::ptr::eq(set.parsed(false).as_ptr(), table.as_ptr()));
}
