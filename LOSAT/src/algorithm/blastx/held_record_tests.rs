use super::{common_code, whole_letters, HeldRecord, BLOCK, LETTERS, LOWER, NONE, ROWS};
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
        .and_then(|source| source.uncut_letters())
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
        assert_eq!(believed.as_deref(), source.believed.as_deref());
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
    let mut letters = *LETTERS;
    letters.sort_unstable();
    assert_eq!(&letters, b"ABCDGHKMNRSTUVWY");
    let lengths = (0..=40).chain([63, 64, 65, 127, 128, 129, 200]);
    for length in lengths {
        let sequence: Vec<u8> = (0..length).map(|at| LETTERS[at % 16]).collect();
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
    let common: Vec<u8> = b"ACGTN".iter().copied().cycle().take(3 * BLOCK).collect();
    // A byte that is no code in the first block, in a later one, in the last letters.
    let late: Vec<Vec<u8>> = [10, BLOCK + 3, 2 * BLOCK + 1, 3 * BLOCK - 1]
        .into_iter()
        .map(|at| {
            let mut letters = common.clone();
            letters[at] = b'X';
            letters
        })
        .collect();
    let short = [&b"ACGTX"[..], b"AC-GT", b"AC*", b"X", b"ACGTACGTACGTACGTN~"];
    for sequence in short.into_iter().chain(late.iter().map(Vec::as_slice)) {
        let mut record = record(sequence, &[], Some(b">q"));
        assert_reads_alike(&record, 0);
        assert_eq!(
            HeldRecord::of(&record, false).flags & (super::PACKED | super::PACKED_2BIT),
            0
        );
        record.lowercase_masks = vec![(0, 0)];
        assert_reads_alike(&record, 0);
    }
}

#[test]
fn blocks_of_common_letters_and_of_others_pack_alike() {
    // `A`, `C`, `G`, `T`, `N` by comparisons and every letter by `ROWS` give one code.
    for byte in 0..=u8::MAX {
        let code = common_code(byte);
        let common = b"ACGTN".contains(&byte.to_ascii_uppercase());
        assert_eq!(code != 0, common, "byte {byte}");
        if common {
            assert_eq!(code, ROWS[usize::from(byte)] & 15, "byte {byte}");
        }
        let row = ROWS[usize::from(byte)];
        assert_eq!(row & LOWER != 0, byte.is_ascii_lowercase(), "byte {byte}");
        let letter = LETTERS.iter().position(|&l| l == byte.to_ascii_uppercase());
        assert_eq!(row & NONE == 0, letter.is_some(), "byte {byte}");
        if let Some(code) = letter {
            assert_eq!(usize::from(row & 15), code, "byte {byte}");
        }
    }
    // Blocks of common letters only, with a rare code (`R`, `U`) in one, lower case in a common
    // block and in a rare one; each record a whole number of blocks and not.
    let common: Vec<u8> = b"ACGTN"
        .iter()
        .copied()
        .cycle()
        .take(4 * BLOCK + 7)
        .collect();
    for (at, letter, masks) in [
        (0, b'A', vec![]),
        (BLOCK + 5, b'R', vec![]),
        (2 * BLOCK, b'U', vec![(3, 9)]),
        (
            4 * BLOCK + 2,
            b'U',
            vec![(BLOCK + 1, BLOCK + 1), (4 * BLOCK, 4 * BLOCK + 6)],
        ),
    ] {
        for length in [
            2,
            BLOCK,
            3 * BLOCK,
            4 * BLOCK + 2,
            4 * BLOCK + 3,
            4 * BLOCK + 4,
            4 * BLOCK + 7,
        ] {
            let mut letters = common[..length].to_vec();
            if at < length {
                letters[at] = letter;
            }
            let masks: Vec<(i32, i32)> = masks
                .iter()
                .filter(|&&(_, right)| right < length)
                .map(|&(left, right)| (left as i32, right as i32))
                .collect();
            let record = record(&letters, &masks, Some(b">q"));
            assert_reads_alike(&record, 0);
            let held = HeldRecord::of(&record, false);
            if letters
                .iter()
                .all(|b| b"ACGT".contains(&b.to_ascii_uppercase()))
            {
                assert_ne!(held.flags & super::PACKED_2BIT, 0);
            } else {
                assert_ne!(held.flags & super::PACKED, 0);
                // Two codes a byte, the first in the high bits, an odd last one with a low half 0.
                let codes: Vec<u8> = letters.iter().map(|&l| ROWS[usize::from(l)] & 15).collect();
                let want: Vec<u8> = codes
                    .chunks(2)
                    .map(|two| two[0] << 4 | two.get(1).copied().unwrap_or(0))
                    .collect();
                assert_eq!(held.data(), want.as_slice(), "length {length}, {at}");
            }
        }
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
    // Title, defline and 2 bits a letter for pure ACGT (rounded up).
    assert_ne!(held.flags & super::PACKED_2BIT, 0);
    assert_eq!(held.block.len(), 7 + 16 + 138);
    assert!(held.extra.is_none());
    // With an ambiguity (`N`), falls back to 4 bits a letter.
    let mut ambig = vec![b'A'; 551];
    ambig[100] = b'N';
    let held_4 = HeldRecord::of(&record(&ambig, &[], Some(b">Query_1 a title")), false);
    assert_ne!(held_4.flags & super::PACKED, 0);
    assert_eq!(held_4.block.len(), 7 + 16 + 276);
    assert!(held_4.extra.is_none());
}

#[test]
fn inline_local_believed_and_fallback_round_trip() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    use std::sync::Arc;
    // Simple local string id across all 4 strands, with and without the mark of a Seq-hist
    // alignment (`BelievedIds::hist`, line RG-XT unit U11: the generated local id of a first word
    // with a range): stored inline, extra stays None, and the ids read back equal, the mark too.
    for strand in [
        SeqLocStrand::Unknown,
        SeqLocStrand::Plus,
        SeqLocStrand::Minus,
        SeqLocStrand::Both,
    ] {
        for hist in [false, true] {
            let mut rec = record(b"ACGTACGT", &[], Some(b""));
            let mut ids = BelievedIds::new(
                vec![ParsedSeqId::Local(ObjectId::Str(b"q42".to_vec()))],
                strand,
            );
            ids.hist = hist;
            rec.source.as_deref_mut().unwrap().believed = Some(Arc::new(ids));
            let held = HeldRecord::of(&rec, false);
            assert_ne!(held.flags & super::LOCAL_BELIEVED, 0);
            assert_eq!(held.flags & super::LOCAL_HIST != 0, hist);
            assert!(held.extra.is_none());
            let (_, believed) = held.source().unwrap();
            assert_eq!(believed.unwrap().hist, hist);
            assert_reads_alike(&rec, 0);
        }
    }
    // Non-local id or modified metadata falls back to Extra::believed and round-trips identically.
    let mut rec = record(b"ACGTACGT", &[], Some(b">q"));
    let mut complex = BelievedIds::new(
        vec![ParsedSeqId::Local(ObjectId::Str(b"q1".to_vec()))],
        SeqLocStrand::Both,
    );
    complex.shown = false;
    rec.source.as_deref_mut().unwrap().believed = Some(Arc::new(complex));
    let held = HeldRecord::of(&rec, false);
    assert_eq!(held.flags & super::LOCAL_BELIEVED, 0);
    assert!(held.extra.is_some());
    assert_reads_alike(&rec, 0);
}

/// Line RG-XT item X7-6c: a held record that the scope found as a `-subject` record gives the
/// archive the found query's Bioseq (`HeldRecord::found_query`): under the local id asked, its
/// title, defline and believed Seq-ids with their mark of a Seq-hist alignment (line RG-XT unit
/// U11: a first word with a range read with `-parse_deflines`, `BelievedIds::hist`, which the
/// inline form of a local id holds too) and its whole letters (in the record's case), of a record
/// read whole and of one cut with its whole letters kept.
#[test]
fn a_found_query_is_the_whole_held_record() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::archive::bioseq::SeqLocStrand;
    use crate::seqid::model::{ObjectId, ParsedSeqId};
    use std::sync::Arc;
    for hist in [false, true] {
        let mut whole = record(b"ACGTNRYKMSWB", &[(1, 2), (9, 10)], Some(b">pir||KCPIR7 q"));
        let mut ids = BelievedIds::new(
            vec![ParsedSeqId::Local(ObjectId::Str(b"KCPIR7".to_vec()))],
            SeqLocStrand::Both,
        );
        ids.hist = hist;
        whole.source.as_deref_mut().unwrap().believed = Some(Arc::new(ids));
        let mut cut = whole.clone();
        cut.keep_around(3, 9, 2);
        cut.cut_in_place(3, 9, true);
        assert_eq!(cut.source.as_deref().unwrap().hist(), hist);
        for held in [&whole, &cut] {
            assert_ne!(HeldRecord::of(held, false).flags & super::LOCAL_BELIEVED, 0);
            let found = HeldRecord::of(held, false).found_query("Query_7");
            assert_eq!(found.internal_id, "Query_7");
            assert_eq!(found.title, whole.title);
            // The whole letters in the record's case (the archive packs them case-blind).
            assert_eq!(found.sequence, whole_letters(&whole).into_owned());
            assert_eq!(found.sequence, whole_letters(held).into_owned());
            assert!(found.sequence.eq_ignore_ascii_case(&whole.sequence));
            let (source, want) = (
                found.source.as_deref().unwrap(),
                whole.source.as_deref().unwrap(),
            );
            assert_eq!(source.defline, want.defline);
            assert_eq!(source.believed.as_deref(), want.believed.as_deref());
            assert_eq!(source.hist(), hist);
            assert!(found.lowercase_masks.is_empty() && found.around.is_none());
            assert!(found.skipped.is_none());
        }
    }
}
