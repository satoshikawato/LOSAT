use super::{whole_letters, HeldRecord, LETTERS};
use crate::algorithm::blastx::input::FastaRecord;
use crate::blastinput::fasta_reader::RecordSource;

fn record(letters: &[u8], lower: &[(i32, i32)], defline: Option<&[u8]>) -> FastaRecord {
    FastaRecord {
        internal_id: "Query_1".to_string(),
        title: b"a title".to_vec(),
        sequence: letters.to_ascii_uppercase(),
        lowercase_masks: lower.to_vec(),
        source: defline.map(|defline| {
            Box::new(RecordSource {
                defline: defline.to_vec(),
                ..RecordSource::default()
            })
        }),
        around: None,
        skipped: None,
    }
}

/// What `set_up_repeat` read of its earlier record before the held form (the reads of the record
/// itself): the letters from `from` on, and the whole letters.
fn letters_from_record(record: &FastaRecord, from: usize) -> Vec<u8> {
    if let Some(uncut) = record
        .source
        .as_deref()
        .and_then(|source| source.uncut.as_deref())
    {
        return uncut.get(from..).unwrap_or_default().to_vec();
    }
    from.checked_sub(record.placement().offset)
        .and_then(|at| record.sequence.get(at..))
        .unwrap_or_default()
        .to_vec()
}

/// Every read of a repeat on `record`, held and not.
fn assert_reads_alike(record: &FastaRecord, around: usize) {
    let held = HeldRecord::of(record, around > 0);
    assert_eq!(held.title(), record.title.as_slice());
    assert_eq!(held.whole_letters(), whole_letters(record).into_owned());
    let source = record.source.as_deref();
    assert_eq!(held.source().is_some(), source.is_some());
    if let (Some((defline, believed)), Some(source)) = (held.source(), source) {
        assert_eq!(defline, source.defline.as_slice());
        assert_eq!(believed.is_some(), source.believed.is_some());
    }
    let total = record.placement().length + record.sequence.len() + 4;
    for from in 0..=total {
        let want = letters_from_record(record, from).to_ascii_uppercase();
        let got = held.letters_from(from, usize::MAX);
        assert_eq!(got, want, "letters from {from}");
        // A shorter read is the start of the longer one.
        assert_eq!(
            held.letters_from(from, 3),
            want[..want.len().min(3)],
            "3 letters from {from}"
        );
    }
    if around > 0 {
        for at in 0..total + around {
            assert_eq!(
                held.record_letter(at),
                record.record_letter(at),
                "letter {at}"
            );
        }
    }
}

#[test]
fn every_iupac_code_and_the_case_runs_come_back_identical() {
    let letters = b"ACGTNRYKMSWBDHVU";
    assert_eq!(LETTERS, letters);
    for length in 0..=40 {
        let sequence: Vec<u8> = (0..length).map(|at| letters[at % 16]).collect();
        assert_reads_alike(&record(&sequence, &[], Some(b">Query_1 a title")), 0);
        // Lower-case runs: a mask over each third letter, a run of two, one at each end.
        let masks: Vec<(i32, i32)> = (0..length as i32)
            .step_by(3)
            .map(|left| (left, (left + 1).min(length as i32 - 1)))
            .collect();
        let mut masked = record(&sequence, &masks, None);
        assert_reads_alike(&masked, 0);
        // Merged runs, adjacent masks as the reader makes them.
        masked.lowercase_masks = if length > 0 {
            vec![(0, length as i32 - 1)]
        } else {
            Vec::new()
        };
        assert_reads_alike(&masked, 0);
    }
}

#[test]
fn a_letter_that_is_no_iupac_code_keeps_the_record_as_bytes() {
    for sequence in [&b"ACGTX"[..], b"AC-GT", b"AC*", b"X", b"ACGTACGTACGTACGTN~"] {
        let mut record = record(sequence, &[], Some(b">q"));
        assert_reads_alike(&record, 0);
        record.lowercase_masks = vec![(0, 0)];
        assert_reads_alike(&record, 0);
    }
}

#[test]
fn a_record_cut_with_its_letters_around_reads_as_the_record_does() {
    for keep_whole in [false, true] {
        for (from, to, around) in [(0, 6, 3), (2, 7, 3), (3, 12, 2), (5, 12, 6), (0, 12, 4)] {
            let mut cut = record(b"ACGTNRYKMSWB", &[(1, 2), (9, 10)], Some(b">q"));
            cut.keep_around(from, to, around);
            cut.cut_in_place(from, to, keep_whole);
            assert_reads_alike(&cut, around);
            // A held record without the letters around reads the same elsewhere.
            let held = HeldRecord::of(&cut, false);
            assert_eq!(held.whole_letters(), whole_letters(&cut).into_owned());
        }
    }
}

#[test]
fn an_empty_record_holds_no_letters() {
    let empty = record(b"", &[], None);
    assert_reads_alike(&empty, 0);
    let held = HeldRecord::of(&empty, false);
    assert!(held.whole_letters().is_empty());
    assert!(held.letters_from(0, 5).is_empty());
    assert!(held.source().is_none());
}

#[test]
fn the_held_form_is_one_block_and_a_small_header() {
    assert!(std::mem::size_of::<HeldRecord>() <= 48);
    let sequence = vec![b'A'; 551];
    let held = HeldRecord::of(&record(&sequence, &[], Some(b">Query_1 a title")), false);
    // Title, defline and 4 bits a letter (an odd length is rounded up).
    assert_eq!(held.block.len(), 7 + 16 + 276);
    assert!(held.extra.is_none());
}
