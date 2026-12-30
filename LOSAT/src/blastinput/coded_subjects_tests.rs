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
