use super::{overlay_ambiguity_runs, AmbiguityRun, NucleotideAmbiguity, SequenceBlock};
use crate::seqdb::{RebuildDna, SeqType};
use crate::utils::random_tests::Random;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:896-945
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:403-442
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2350-2385
/// `GetBioseq`'s data of three nucleotides of 5 bases whose last stored byte holds bits after
/// the last base (as NCBI's distributed databases have): without a word of ambiguity data (none,
/// or 3 bytes) `ncbi2na` keeps those bits and clears the count; with ambiguity data (a run of N
/// over the last base) `ncbi4na` clears them first, so the half byte after the last base is A
/// (1).
#[test]
fn seq_data_keeps_the_stored_bits_of_ncbi2na_and_clears_them_for_ncbi4na() {
    let block = SequenceBlock {
        seqtype: SeqType::Nucleotide,
        first_ordinal: 0,
        first_oid: 0,
        path: std::path::PathBuf::from("test.nsq"),
        data: vec![
            0x1B, 0xBD, // ACGT, G and the bits 1111, count 1
            0x1B, 0xBD, 0, 0, 0, 1, 0xF0, 0, 0, 4, // the same, one run: N at base 4
            0x1B, 0xBD, 0x80, 0, 0, // the same, 3 bytes of ambiguity data: no word
        ],
        data_start: 0,
        seq_offsets: vec![0, 2, 12, 17],
        amb_offsets: vec![2, 4, 14],
        stopped_at_negative: false,
        amb_error: None,
    };
    assert_eq!(
        block.nucleotide_seq_data(0).unwrap(),
        (true, vec![0x1B, 0xBC])
    );
    assert_eq!(
        block.nucleotide_seq_data(2).unwrap(),
        (true, vec![0x1B, 0xBC])
    );
    assert_eq!(
        block.nucleotide_seq_data(1).unwrap(),
        (false, vec![0x12, 0x48, 0xF1])
    );
    assert_eq!(block.nucleotide_iupac(1).unwrap(), b"ACGTN");
}

/// The letters of the whole sequence with every run applied in stored order (the decode
/// that `SequenceBlock` does), the reference for any range.
fn whole_decode(length: usize, runs: &[AmbiguityRun]) -> Vec<u8> {
    let mut letters = vec![b'A'; length];
    overlay_ambiguity_runs(runs, false, 0, length, &mut letters);
    letters
}

fn check(length: usize, runs: Vec<AmbiguityRun>, rng: &mut Random, ranges: usize) -> bool {
    let whole = whole_decode(length, &runs);
    let ambiguity = NucleotideAmbiguity::new(length, 0, runs, None);
    for _ in 0..ranges {
        let from = rng.below(length as u64 + 1) as usize;
        let to = from + rng.below((length - from) as u64 + 1) as usize;
        let mut letters = vec![b'A'; to - from];
        ambiguity.overlay(from, to, &mut letters);
        assert_eq!(letters, whole[from..to], "range {from}..{to}");
    }
    ambiguity.ordered
}

/// The ambiguity loop of `nucleotide_blastna` over the whole sequence.
fn whole_runs(runs: &[AmbiguityRun], seq: &mut [u8]) {
    let region_end = seq.len() as i64;
    for run in runs {
        let mut position = i64::from(run.offset as i32);
        let row_len = i64::from(run.length);
        if position + row_len <= 0 {
            continue;
        }
        if position >= region_end {
            break;
        }
        for _ in 0..row_len {
            if position >= 0 && position < region_end {
                seq[position as usize] = run.ncbi4na;
            }
            position += 1;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:803-842
/// NCBI's rebuild of one region `[begin, end)` of `seq`: the runs in stored order, a run that
/// ends at or before `begin` skipped, the first that starts at or after `end` stopping the loop.
fn slice_runs(runs: &[AmbiguityRun], begin: i64, end: i64, seq: &mut [u8]) {
    for run in runs {
        let mut position = i64::from(run.offset as i32);
        let row_len = i64::from(run.length);
        if position + row_len <= begin {
            continue;
        }
        if position >= end {
            break;
        }
        for _ in 0..row_len {
            if position >= begin && position < end {
                seq[position as usize] = run.ncbi4na;
            }
            position += 1;
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
// The data loader's letters of a range (`Volume::loader_iupac_range_with`) are those of NCBI's
// rebuild of each 65,536-base slice as its own region (`slice_runs`), for runs in any order over
// sequences of more than one slice; with runs whose offsets do not decrease (`descend` false),
// the whole decode's.
#[test]
fn the_loader_rebuilds_each_slice_as_its_own_region() {
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let mut descending = 0;
    for case in 0..80 {
        let length = super::LOADER_SLICE + 1 + rng.below(140_000) as usize;
        let mut runs = Vec::new();
        for _ in 0..1 + rng.below(30) {
            let offset = rng.below(length as u64) as u32;
            let longest = (length - offset as usize).min(if rng.below(8) == 0 { 3000 } else { 20 });
            runs.push(AmbiguityRun {
                offset,
                length: 1 + rng.below(longest as u64) as u32,
                ncbi4na: rng.below(16) as u8,
            });
        }
        if case % 2 == 0 {
            runs.sort_by_key(|run| run.offset);
        }
        let ambiguity = NucleotideAmbiguity::new(length, 0, runs.clone(), None);
        assert_eq!(
            ambiguity.descend,
            super::na8_runs_descend(&runs),
            "case {case}"
        );
        descending += usize::from(ambiguity.descend);
        let mut model = vec![1u8; length];
        for start in (0..length).step_by(super::LOADER_SLICE) {
            let end = (start + super::LOADER_SLICE).min(length);
            slice_runs(&runs, start as i64, end as i64, &mut model);
        }
        let mut whole = vec![1u8; length];
        whole_runs(&runs, &mut whole);
        let iupac = |codes: &[u8]| -> Vec<u8> {
            codes
                .iter()
                .map(|&code| super::NCBI4NA_TO_IUPAC[usize::from(code & 0xF)])
                .collect()
        };
        for _ in 0..20 {
            let from = rng.below(length as u64) as usize;
            let to = from + 1 + rng.below((length - from) as u64) as usize;
            let (first, end) = ambiguity.loader_span(from, to);
            assert!(first <= from && to <= end && end <= length, "case {case}");
            let mut letters = vec![b'A'; end - first];
            ambiguity.loader_overlay(first, end, &mut letters);
            let range = from - first..to - first;
            assert_eq!(
                letters[range.clone()],
                iupac(&model[from..to])[..],
                "case {case}, {from}..{to}"
            );
            if !ambiguity.descend {
                assert_eq!(
                    letters[range],
                    iupac(&whole[from..to])[..],
                    "case {case}, {from}..{to}"
                );
            }
        }
    }
    assert!(descending > 20, "{descending} cases with runs that descend");
}

// The runs over ranges give NCBI's rebuild of each range as its own region (`slice_runs`), for
// ordered runs, shuffled and overlapping ones, offsets of 2^31 and more (negative as NCBI's
// Int4), runs past the end, and ranges that touch (the formatter's chunks); and, whenever the
// runs' offsets do not decrease (`na8_runs_descend` false: every case sorted by its Int4
// offset), the whole decode's bytes inside every range: the equivalence that lets the readers
// of the whole sequence keep its decode for intact databases.
#[test]
fn runs_over_ranges_equal_the_whole_decode_inside_them() {
    let mut rng = Random::xorshift(0x2545_F491_4F6C_DD1D);
    for case in 0..400 {
        let length = 1 + rng.below(3000) as usize;
        let mut runs = Vec::new();
        for _ in 0..rng.below(40) {
            let offset = match rng.below(20) {
                0 => 0x8000_0000u32 + rng.below(1 << 20) as u32,
                1 => length as u32 + rng.below(100) as u32,
                2 => u32::MAX - rng.below(50) as u32,
                _ => rng.below(length as u64) as u32,
            };
            let longest = if rng.below(10) == 0 { 5000 } else { 20 };
            runs.push(AmbiguityRun {
                offset,
                length: 1 + rng.below(longest) as u32,
                ncbi4na: rng.below(16) as u8,
            });
        }
        match case % 3 {
            0 => runs.sort_by_key(|run| run.offset as i32),
            1 => runs.sort_by_key(|run| run.offset),
            _ => {}
        }
        let descend = super::na8_runs_descend(&runs);
        if case % 3 == 0 {
            assert!(!descend, "case {case}");
        }
        let mut ranges = Vec::new();
        let mut at = 0usize;
        while at < length {
            let from = at + rng.below(200) as usize;
            let to = (from + rng.below(300) as usize).min(length);
            if from < to {
                ranges.push((from, to));
            }
            at = if case % 4 == 0 {
                to.max(at + 1)
            } else {
                to + 1 + rng.below(100) as usize
            };
        }
        let mut whole = vec![1u8; length];
        whole_runs(&runs, &mut whole);
        let mut ranged = vec![1u8; length];
        super::x_overlay_runs_in_ranges(
            &runs,
            &ranges,
            &mut ranged,
            |at| at,
            length,
            &super::X_NCBI4NA,
            true,
        );
        let mut kept = vec![1u8; length];
        super::x_overlay_runs_in_ranges(
            &runs,
            &ranges,
            &mut kept,
            |at| at,
            length,
            &super::X_NCBI4NA,
            false,
        );
        // Every stored base A (code 0, NCBI4na 1), as the decodes above start.
        let packed = vec![0u8; length / 4 + 1];
        for &(from, to) in &ranges {
            assert_eq!(
                super::na8_slice_codes(&packed, &runs, from, to),
                ranged[from..to],
                "case {case}, range {from}..{to}"
            );
            assert_eq!(
                kept[from..to],
                whole[from..to],
                "case {case}, range {from}..{to}"
            );
            let mut slice = vec![1u8; length];
            slice_runs(&runs, from as i64, to as i64, &mut slice);
            assert_eq!(
                ranged[from..to],
                slice[from..to],
                "case {case}, range {from}..{to}"
            );
            if !descend {
                assert_eq!(
                    ranged[from..to],
                    whole[from..to],
                    "case {case}, range {from}..{to}"
                );
            }
        }
    }
}

#[test]
fn many_runs_and_many_ranges_equal_the_whole_decode() {
    let mut rng = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    // 3000 ordered runs of 1..=20 bases with gaps of 0..=30 bases (NCBI's layout).
    let mut runs = Vec::new();
    let mut at = 5u32;
    for _ in 0..3000 {
        let length = 1 + rng.below(20) as u32;
        runs.push(AmbiguityRun {
            offset: at,
            length,
            ncbi4na: 2 + rng.below(14) as u8,
        });
        at += length + rng.below(31) as u32;
    }
    let length = at as usize + 10;
    assert!(check(length, runs.clone(), &mut rng, 5000));
    // Ranges that start inside a run, end inside one, or lie between two.
    for run in runs.iter().step_by(97) {
        let mut one = [b'A'; 2];
        let ambiguity = NucleotideAmbiguity::new(length, 0, runs.clone(), None);
        ambiguity.overlay(run.offset as usize, run.offset as usize + 1, &mut one[..1]);
        assert_ne!(one[0], b'A');
    }
    // Stored runs that overlap or are out of order: every run applies in stored order, so
    // a later run still overwrites an earlier one.
    let mut messy = runs.clone();
    messy.swap(10, 2900);
    messy.push(AmbiguityRun {
        offset: 7,
        length: 5000,
        ncbi4na: 3,
    });
    messy.push(AmbiguityRun {
        offset: 100,
        length: 3,
        ncbi4na: 9,
    });
    assert!(!check(length, messy, &mut rng, 5000));
}

#[test]
fn a_range_outside_every_run_stays_unchanged() {
    let runs = vec![AmbiguityRun {
        offset: 10,
        length: 4,
        ncbi4na: 15,
    }];
    let ambiguity = NucleotideAmbiguity::new(40, 0, runs, None);
    for (from, to) in [(0, 10), (14, 40), (0, 0), (40, 40)] {
        let mut letters = vec![b'C'; to - from];
        ambiguity.overlay(from, to, &mut letters);
        assert!(letters.iter().all(|&letter| letter == b'C'), "{from}..{to}");
    }
    let mut letters = vec![b'C'; 6];
    ambiguity.overlay(8, 14, &mut letters);
    assert_eq!(letters, b"CCNNNN");
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:455-471
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:590-607
/// NCBI's decode of `length` stored bases to BLASTNA, the reference of `x_blastna_by_byte`: each
/// base `1 << p` from its two bits, then the runs' NCBI4na codes (`rebuild`: `whole_runs` or
/// `slice_runs`), then every byte mapped.
fn blastna_by_base(packed: &[u8], length: usize, rebuild: impl Fn(&mut [u8])) -> Vec<u8> {
    let mut seq: Vec<u8> = (0..length)
        .map(|at| 1 << ((packed[at / 4] >> (6 - 2 * (at % 4))) & 3))
        .collect();
    rebuild(&mut seq);
    for base in &mut seq {
        *base = super::NCBINA8_TO_BLASTNA8[usize::from(*base & 0xF)];
    }
    seq
}

// The by-byte decode gives the bytes of NCBI's two passes (`blastna_by_base`), for the whole
// sequence and for ranges that start and end inside a stored byte, with every stored byte
// value, ordered and shuffled runs, runs of each code, offsets of 2^31 and more (negative as
// NCBI's Int4) and runs past the end. The reader of one range at a time (`XStoredLetters`) gives
// the whole decode's bytes, whether or not it searches the runs of a range.
#[test]
fn the_by_byte_decode_equals_the_by_base_decode() {
    let mut rng = Random::xorshift(0x0DDB_1A5E_5BAD_5EED);
    let (mut searched, mut walked, mut wrapped) = (0, 0, 0);
    for case in 0..600 {
        let mut length = 1 + rng.below(if case % 3 == 0 { 9 } else { 4000 }) as usize;
        let mut packed: Vec<u8> = (0..length.div_ceil(4))
            .map(|_| rng.below(256) as u8)
            .collect();
        if case == 0 {
            // Every stored byte value once.
            packed = (0..=255u8).collect();
            length = packed.len() * 4;
        }
        let mut runs = Vec::new();
        for _ in 0..rng.below(30) {
            let offset = match rng.below(20) {
                0 => 0x8000_0000u32 + rng.below(1 << 20) as u32,
                1 => length as u32 + rng.below(100) as u32,
                2 => u32::MAX - rng.below(50) as u32,
                _ => rng.below(length as u64) as u32,
            };
            let longest = if rng.below(10) == 0 { 5000 } else { 20 };
            runs.push(AmbiguityRun {
                offset,
                length: 1 + rng.below(longest) as u32,
                ncbi4na: rng.below(16) as u8,
            });
        }
        if case % 2 == 0 {
            runs.sort_by_key(|run| run.offset);
        }
        if matches!(case % 10, 2 | 5 | 7 | 9) {
            // Runs in order inside the sequence or past its end, as NCBI writes them.
            runs.sort_by_key(|run| run.offset);
            let mut end = 0;
            runs.retain(|run| {
                let kept = run.offset >= end && run.offset < 0x8000_0000;
                end = if kept { run.offset + run.length } else { end };
                kept
            });
        }
        if case % 10 == 2 {
            runs.push(AmbiguityRun {
                offset: u32::MAX - 9,
                length: 30,
                ncbi4na: 15,
            });
        }
        let by_base = blastna_by_base(&packed, length, |seq| whole_runs(&runs, seq));
        let mut by_byte = vec![0u8; length];
        super::x_blastna_by_byte(
            &packed,
            length,
            &runs,
            &[(0, length)],
            &mut by_byte,
            |at| at,
            false,
        );
        assert_eq!(by_byte, by_base, "case {case}, whole");
        let stored = super::XStoredLetters::held(&packed, length, &runs);
        if runs.len() > 1 {
            *(if stored.ordered {
                &mut searched
            } else {
                &mut walked
            }) += 1;
            // A run in order whose end, as NCBI's `Int4`, lies inside the sequence.
            let over_the_start = |run: &AmbiguityRun| {
                (run.offset as i32) < 0 && run.offset as i32 + run.length as i32 > 0
            };
            wrapped +=
                usize::from(super::runs_in_order(&runs) && over_the_start(&runs[runs.len() - 1]));
        }
        for _ in 0..40 {
            let from = rng.below(length as u64) as usize;
            let to = from + rng.below((length - from).min(90) as u64 + 1) as usize;
            let mut letters = vec![201u8; to - from];
            stored.blastna_into(from, to, &mut letters).unwrap();
            assert_eq!(letters, by_base[from..to], "case {case}, {from}..{to}");
        }
        let mut ranges = Vec::new();
        let mut at = rng.below(7) as usize;
        while at < length {
            let to = (at + 1 + rng.below(if case % 2 == 0 { 9 } else { 300 }) as usize).min(length);
            ranges.push((at, to));
            at = to + rng.below(12) as usize;
        }
        let in_ranges = blastna_by_base(&packed, length, |seq| {
            for &(from, to) in &ranges {
                slice_runs(&runs, from as i64, to as i64, seq);
            }
        });
        let mut by_base = vec![201u8; length];
        for &(from, to) in &ranges {
            by_base[from..to].copy_from_slice(&in_ranges[from..to]);
        }
        let mut by_byte = vec![201u8; length];
        super::x_blastna_by_byte(&packed, length, &runs, &ranges, &mut by_byte, |at| at, true);
        assert_eq!(by_byte, by_base, "case {case}, ranges {ranges:?}");
    }
    assert!(
        searched > 50 && walked > 50 && wrapped > 10,
        "{searched} {walked} {wrapped}"
    );
}

/// An old-format ambiguity entry (`decode_ambiguity_runs`): NCBI4na `code`, `length` bases (1
/// to 16) from `offset` (24 bits).
fn old_entry(code: u32, length: u32, offset: u32) -> u32 {
    code << 28 | (length - 1) << 24 | offset
}

/// A new-format ambiguity entry, two words: NCBI4na `code`, `length` bases (1 to 4096) from the
/// signed `offset`.
fn new_entry(code: u32, length: u32, offset: i32) -> [u32; 2] {
    [code << 28 | (length - 1) << 16, offset as u32]
}

/// Ambiguity data shorter than their count: `Na8`'s rebuild of a region reads past them unless
/// an entry they hold starts at or past the region's end (its loop stops there), so the reach is
/// one past the greatest signed offset of the entries held, every region of data that hold none;
/// the runs of the read past them are every entry held (all start before the end), and
/// `decode_ambiguity_runs` still fails with the old text for every caller, `Na4` too.
#[test]
fn an_overrun_reaches_one_past_the_greatest_offset_held() {
    use super::{decode_ambiguity_runs, x_decode_ambiguity_runs, AmbiguityReach};
    const OVERRUN: &str = "the ambiguity data are shorter than their count";
    let length = 200;
    // Old format: 5 entries counted, 3 held, offsets 10, 100, 50 (the greatest not the last).
    let old = vec![
        5,
        old_entry(15, 4, 10),
        old_entry(2, 16, 100),
        old_entry(4, 3, 50),
    ];
    // New format: 7 words counted, 5 held (2 entries and half of a third), offsets -1 and 120.
    let mut new = vec![0x8000_0000 | 7];
    new.extend(new_entry(15, 8, -1));
    new.extend(new_entry(3, 30, 120));
    new.push(new_entry(2, 2, 199)[0]);
    // Counted entries, none held.
    let none = vec![3];
    for (words, reach) in [(&old, 101), (&new, 121), (&none, i64::MIN)] {
        let reach = AmbiguityReach(reach);
        for end in 0..=length {
            let (runs, read_past) =
                x_decode_ambiguity_runs(words, RebuildDna::Na8, end, length as u64).unwrap();
            assert_eq!(
                read_past.is_some(),
                reach.reads_past(end),
                "{words:x?} end {end}"
            );
            if let Some(read_past) = read_past {
                assert_eq!(read_past, reach, "{words:x?} end {end}");
            }
            let decoded = decode_ambiguity_runs(words, RebuildDna::Na8, end, length as u64);
            match read_past {
                Some(_) => assert_eq!(decoded, Err(OVERRUN), "{words:x?} end {end}"),
                None => assert_eq!(decoded, Ok(runs), "{words:x?} end {end}"),
            }
        }
        assert_eq!(
            decode_ambiguity_runs(words, RebuildDna::Na4, length, length as u64),
            Err(OVERRUN)
        );
        assert_eq!(
            x_decode_ambiguity_runs(words, RebuildDna::Na4, length, length as u64),
            Err(OVERRUN)
        );
    }
    let run = |offset, length, ncbi4na| AmbiguityRun {
        offset,
        length,
        ncbi4na,
    };
    // Past the reach every entry held is read, each cut to the region.
    assert_eq!(
        x_decode_ambiguity_runs(&old, RebuildDna::Na8, 105, length as u64),
        Ok((
            vec![run(10, 4, 15), run(100, 5, 2), run(50, 3, 4)],
            Some(AmbiguityReach(101))
        ))
    );
    // Before it the loop stops at the first entry at or past the end.
    assert_eq!(
        x_decode_ambiguity_runs(&old, RebuildDna::Na8, 100, length as u64),
        Ok((vec![run(10, 4, 15)], None))
    );
    assert_eq!(
        x_decode_ambiguity_runs(&new, RebuildDna::Na8, length, length as u64),
        Ok((
            vec![run(0, 7, 15), run(120, 30, 3)],
            Some(AmbiguityReach(121))
        ))
    );
    // Data of their full count read as before by both rebuilds (with their other errors),
    // whatever the end.
    let full = vec![2, old_entry(15, 4, 10), old_entry(4, 3, 50)];
    for end in [1, 11, 52, length] {
        for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
            let decoded = decode_ambiguity_runs(&full, rebuild, end, length as u64);
            assert_eq!(
                x_decode_ambiguity_runs(&full, rebuild, end, length as u64),
                decoded.map(|runs| (runs, None)),
                "{rebuild:?} end {end}"
            );
        }
    }
}

/// The end of the slices of NCBI's data loader that hold the bases before `to`: a slice's end
/// (65,536 bases each), cut at the sequence's end; a sequence of one slice is its own region.
#[test]
fn the_loader_end_is_the_end_of_the_slice_of_the_last_base_read() {
    use super::loader_end;
    assert_eq!(loader_end(100, 1), 100);
    assert_eq!(loader_end(100, 100), 100);
    assert_eq!(loader_end(65_536, 3), 65_536);
    assert_eq!(loader_end(200_000, 1), 65_536);
    assert_eq!(loader_end(200_000, 65_536), 65_536);
    assert_eq!(loader_end(200_000, 65_537), 131_072);
    assert_eq!(loader_end(200_000, 196_609), 200_000);
    assert_eq!(loader_end(200_000, 200_000), 200_000);
}

#[test]
fn ncbi_protein_length_wraps_signed_32_bit_boundaries() {
    use super::ncbi_protein_length;
    assert_eq!(ncbi_protein_length(0), 0);
    assert_eq!(ncbi_protein_length(1), 1);
    assert_eq!(ncbi_protein_length(i32::MAX as u32), i32::MAX);
    assert_eq!(ncbi_protein_length(1u32 << 31), i32::MIN);
    assert_eq!(ncbi_protein_length((1u32 << 31) + 10), -2_147_483_638);
    assert_eq!(ncbi_protein_length(u32::MAX), -1);
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:302-344
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1828-1838
#[test]
fn ncbi_nucleotide_length_keeps_the_narrowed_whole_bytes_and_widens_the_product() {
    use super::{ncbi_nucleotide_length, ncbi_whole_bytes};
    // NCBI's defined narrowing of the offsets' difference less one to `int`, kept.
    assert_eq!(ncbi_whole_bytes(10, 11), 0);
    assert_eq!(ncbi_whole_bytes(10, 10), -1);
    assert_eq!(ncbi_whole_bytes(10, 2), -9);
    assert_eq!(ncbi_whole_bytes(0, (1 << 29) + 6), (1 << 29) + 5);
    assert_eq!(ncbi_whole_bytes(0, (1u32 << 31) + 6), -2_147_483_643);
    assert_eq!(ncbi_whole_bytes(4, u32::MAX), -6);
    // Four bases a whole byte plus the last byte's two low bits, in 64 bits: past NCBI's wrap
    // at `2^29` whole bytes (approved exception 40), negative exactly where the bytes are.
    assert_eq!(ncbi_nucleotide_length(0, 0xFF), 3);
    assert_eq!(ncbi_nucleotide_length(-1, 3), -1);
    assert_eq!(ncbi_nucleotide_length((1 << 29) - 1, 3), (1 << 31) - 1);
    assert_eq!(ncbi_nucleotide_length(1 << 29, 0), 1 << 31);
    assert_eq!(ncbi_nucleotide_length((1 << 29) + 5, 2), (1i64 << 31) + 22);
    assert_eq!(ncbi_nucleotide_length((1 << 30) + 5, 0), (1i64 << 32) + 20);
    assert_eq!(
        ncbi_nucleotide_length(i32::MAX, 3),
        4 * i64::from(i32::MAX) + 3
    );
    assert_eq!(ncbi_nucleotide_length(-2_147_483_643, 3), -8_589_934_569);
    assert_eq!(
        ncbi_nucleotide_length(i32::MIN, 3),
        4 * i64::from(i32::MIN) + 3
    );
}

fn push_be_u32s(out: &mut Vec<u8>, vals: &[u32]) {
    for &v in vals {
        out.extend_from_slice(&v.to_be_bytes());
    }
}

fn assert_empty_sentinels(blk: &super::SequenceBlock, idx: usize) {
    assert_eq!(blk.protein_with_sentinels(idx), &[0, 0]);
}

/// Writes a minimal version-4 BLAST index file (`.pin` or `.nin`) with the given metadata and
/// offset arrays for unit testing length handling without allocating gigabyte buffers.
fn write_v4_index(
    path: &std::path::Path,
    seqtype: SeqType,
    volume_length: u64,
    max_length: u32,
    seq_offsets: &[u32],
    amb_offsets: Option<&[u32]>,
) {
    let num_oids = (seq_offsets.len() - 1) as u32;
    let mut out = Vec::new();
    out.extend_from_slice(&4u32.to_be_bytes());
    let code: u32 = match seqtype {
        SeqType::Protein => 1,
        SeqType::Nucleotide => 0,
    };
    out.extend_from_slice(&code.to_be_bytes());
    let title = b"unit";
    out.extend_from_slice(&(title.len() as u32).to_be_bytes());
    out.extend_from_slice(title);
    let date = b"Jan 1, 2026  12:00 PM";
    out.extend_from_slice(&(date.len() as u32).to_be_bytes());
    out.extend_from_slice(date);
    out.extend_from_slice(&num_oids.to_be_bytes());
    out.extend_from_slice(&volume_length.to_le_bytes());
    out.extend_from_slice(&max_length.to_be_bytes());
    for _ in 0..=num_oids {
        out.extend_from_slice(&0u32.to_be_bytes());
    }
    push_be_u32s(&mut out, seq_offsets);
    if let Some(amb) = amb_offsets {
        push_be_u32s(&mut out, amb);
    }
    std::fs::write(path, out).unwrap();
}

/// Writes a sparse `.psq` file of `total_len` bytes with sentinel `0` at offset 0 and any
/// `(offset, bytes)` segments placed inside it; the tail up to `total_len` is extended via
/// `set_len` so no multi-gigabyte buffer is allocated or written.
fn write_sparse_psq(path: &std::path::Path, total_len: u64, segments: &[(u64, &[u8])]) {
    use std::io::{Seek, SeekFrom, Write};
    let mut f = std::fs::File::create(path).unwrap();
    f.write_all(&[0u8]).unwrap();
    for &(offset, bytes) in segments {
        f.seek(SeekFrom::Start(offset)).unwrap();
        f.write_all(bytes).unwrap();
    }
    f.set_len(total_len).unwrap();
}

#[cfg(unix)]
fn write_oidlist_file(path: &std::path::Path, num_oids: u32) {
    let mut bytes = num_oids.to_be_bytes().to_vec();
    let words = (num_oids as usize).div_ceil(32);
    for w in 0..words {
        let mut word = 0u32;
        for bit in 0..32 {
            let oid = (w * 32 + bit) as u32;
            if oid < num_oids {
                word |= 1u32 << (31 - bit);
            }
        }
        bytes.extend_from_slice(&word.to_be_bytes());
    }
    std::fs::write(path, bytes).unwrap();
}

// The first protein starts at byte 1 of the sequence file; the mapping ends at the page's end, or at
// the file's where that is a whole page.
#[test]
fn protein_mapped_bytes_run_from_the_files_start_to_its_last_pages_end() {
    use crate::utils::test_dir::TempDir;
    let dir = TempDir::unique("mapped-bytes");
    let root: &std::path::Path = &dir;
    for (file_len, mapped) in [(84u64, 4096i64), (4096, 4096), (4097, 8192)] {
        let base = root.join(format!("p{file_len}"));
        write_v4_index(
            &base.with_extension("pin"),
            SeqType::Protein,
            file_len - 3,
            file_len as u32 - 43,
            &[1, 42, file_len as u32],
            None,
        );
        write_sparse_psq(&base.with_extension("psq"), file_len, &[]);
        std::fs::write(base.with_extension("phr"), b"").unwrap();
        let volume = super::Volume::open(&base, SeqType::Protein).unwrap();
        assert_eq!(volume.protein_mapped_bytes(0), Some((-1, mapped - 1)));
        assert_eq!(volume.protein_mapped_bytes(1), Some((-42, mapped - 42)));
        assert_eq!(volume.protein_mapped_bytes(2), None);
    }
}

#[test]
fn sparse_volumes_match_ncbi_32bit_longest_lengths() {
    use crate::seqdb::{BlockRange, SearchPath, SeqDb};
    use crate::utils::test_dir::TempDir;

    const TWO_POW_31: u32 = 1u32 << 31;
    let dir = TempDir::unique("prot32-unit");
    let root: &std::path::Path = &dir;

    // 2. Single 0-residue protein volume (`db0`) and normal 40-residue volume (`dbs`).
    write_v4_index(&root.join("db0.pin"), SeqType::Protein, 0, 0, &[1, 2], None);
    write_sparse_psq(&root.join("db0.psq"), 2, &[]);
    std::fs::write(root.join("db0.phr"), b"").unwrap();

    let residues = [1u8; 40];
    write_v4_index(
        &root.join("dbs.pin"),
        SeqType::Protein,
        40,
        40,
        &[1, 42],
        None,
    );
    write_sparse_psq(&root.join("dbs.psq"), 42, &[(1, &residues)]);
    std::fs::write(root.join("dbs.phr"), b"").unwrap();

    // 3. Single volume with an empty protein between two normal proteins (`mix0`: [40, 0, 40]):
    // must use the single-read fast path and reuse the caller's `kept` buffer.
    write_v4_index(
        &root.join("mix0.pin"),
        SeqType::Protein,
        80,
        40,
        &[1, 42, 43, 84],
        None,
    );
    write_sparse_psq(
        &root.join("mix0.psq"),
        84,
        &[(1, &residues), (43, &residues)],
    );
    std::fs::write(root.join("mix0.phr"), b"").unwrap();

    // 4. Nucleotide volume whose `.nin` max_length is 2^31: NCBI's `GetMaxLength` is the `int` of
    // the stored `Uint4` (a defined conversion, not the overflow of approved exception 40), so the
    // volume set's maximum from 0 stays 0, as for a protein (NCBI BLAST+ 2.17.0: blastdbcmd
    // `-info` prints `Longest sequence: 0 bases`, frozen row `hm_info` of `nonasc_xprog`).
    write_v4_index(
        &root.join("nucl.nin"),
        SeqType::Nucleotide,
        u64::from(TWO_POW_31),
        TWO_POW_31,
        &[0, 4],
        Some(&[4, 4]),
    );
    std::fs::write(root.join("nucl.nsq"), [0u8; 4]).unwrap();
    std::fs::write(root.join("nucl.nhr"), b"").unwrap();

    let path = SearchPath::new(root, None, None);

    // Check db0
    let db = SeqDb::open_search_in(b"db0", SeqType::Protein, &path).unwrap();
    assert_eq!(db.max_length().unwrap(), 0);
    assert_eq!(db.protein_length_i32(0).unwrap(), 0);
    db.check_protein_range(0).unwrap();
    let blk = db.read_protein_search_sequence(0).unwrap();
    assert_empty_sentinels(&blk, 0);

    // Check mix0 ([40, 0, 40]) reuses `kept` on the single-read fast path
    let db = SeqDb::open_search_in(b"mix0", SeqType::Protein, &path).unwrap();
    assert_eq!(db.x_protein_lengths_i32(0, 3).unwrap(), vec![40, 0, 40]);
    let mut kept = Vec::with_capacity(256);
    let kept_ptr = kept.as_ptr();
    let blk = db
        .x_read_protein_search_block_into(
            BlockRange {
                volume: 0,
                first: 0,
                end: 3,
                first_ordinal: 0,
            },
            &mut kept,
        )
        .unwrap();
    assert_eq!(blk.protein_bytes().as_ptr(), kept_ptr);
    assert_eq!(blk.protein(0), &residues);
    assert_empty_sentinels(&blk, 1);
    assert_eq!(blk.protein(2), &residues);

    // A nucleotide volume's max_length >= 2^31 is NCBI's `int`: the volume set keeps 0.
    let ndb = SeqDb::open_search_in(b"nucl", SeqType::Nucleotide, &path).unwrap();
    assert_eq!(ndb.max_length().unwrap(), 0);

    // 5. Sparse >= 2^31-residue protein volumes (Unix sparse holes; Windows CLI coverage lives in
    // `LOSAT/tests/protein_db_32bit_lengths.rs` via `fsutil sparse setflag`).
    #[cfg(unix)]
    {
        let dbh = root.join("dbh");
        write_v4_index(
            &root.join("dbh.pin"),
            SeqType::Protein,
            u64::from(TWO_POW_31),
            TWO_POW_31,
            &[1, TWO_POW_31 + 2],
            None,
        );
        write_sparse_psq(&root.join("dbh.psq"), u64::from(TWO_POW_31) + 2, &[]);
        std::fs::write(root.join("dbh.phr"), b"").unwrap();

        // Single volume mixing a 40-residue protein followed by a 2^31-residue protein (`mix2`).
        let m2_s1 = 42u32;
        let m2_s2 = m2_s1 + TWO_POW_31 + 1;
        write_v4_index(
            &root.join("mix2.pin"),
            SeqType::Protein,
            u64::from(TWO_POW_31) + 40,
            TWO_POW_31,
            &[1, m2_s1, m2_s2],
            None,
        );
        write_sparse_psq(&root.join("mix2.psq"), u64::from(m2_s2), &[(1, &residues)]);
        std::fs::write(root.join("mix2.phr"), b"").unwrap();

        // 2^31 + 10 volume (`dbg`) for `read_protein_slice_at` tail reads without allocating 2 GiB.
        let dbg_len = TWO_POW_31 + 10;
        let tail20: [u8; 20] = [
            1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22,
        ];
        write_v4_index(
            &root.join("dbg.pin"),
            SeqType::Protein,
            u64::from(dbg_len),
            dbg_len,
            &[1, dbg_len + 2],
            None,
        );
        write_sparse_psq(
            &root.join("dbg.psq"),
            u64::from(dbg_len) + 2,
            &[(u64::from(dbg_len) - 19, &tail20)],
        );
        std::fs::write(root.join("dbg.phr"), b"").unwrap();

        // Aliases: dba (dbh + dbs), dbh_len0 (LENGTH 0), dba_ol (OIDLIST triggering x_ScanTotals).
        std::fs::write(root.join("dba.pal"), "TITLE dba\nDBLIST dbh dbs\n").unwrap();
        std::fs::write(
            root.join("dbh_len0.pal"),
            "TITLE dbh_len0\nDBLIST dbh\nLENGTH 0\n",
        )
        .unwrap();
        write_oidlist_file(&root.join("ol2.msk"), 2);
        std::fs::write(
            root.join("dba_ol.pal"),
            "TITLE dba_ol\nDBLIST dbh dbs\nOIDLIST ol2.msk\n",
        )
        .unwrap();

        // Check dbh
        let db = SeqDb::open_search_in(b"dbh", SeqType::Protein, &path).unwrap();
        assert_eq!(db.max_length().unwrap(), 0);
        assert_eq!(db.protein_length_i32(0).unwrap(), i32::MIN);
        db.check_protein_range(0).unwrap();
        let blk = db
            .read_protein_search_block(BlockRange {
                volume: 0,
                first: 0,
                end: 1,
                first_ordinal: 0,
            })
            .unwrap();
        assert_empty_sentinels(&blk, 0);
        assert!(dbh.with_extension("psq").exists());

        // Check dbg tail slice reads
        let db = SeqDb::open_search_in(b"dbg", SeqType::Protein, &path).unwrap();
        assert_eq!(db.protein_length_i32(0).unwrap(), -2_147_483_638);
        let at = db.locate_oid(0).unwrap();
        assert_eq!(
            db.read_protein_slice_at(at, u64::from(TWO_POW_31) - 2, 12)
                .unwrap(),
            &tail20[8..]
        );
        assert_eq!(
            db.read_protein_slice_at(at, u64::from(TWO_POW_31) - 9, 19)
                .unwrap(),
            &tail20[1..]
        );

        // Check single-volume mixed [40, 2^31] reads 40 residues for OID 0 and zero bytes for OID 1
        let db = SeqDb::open_search_in(b"mix2", SeqType::Protein, &path).unwrap();
        assert_eq!(db.max_length().unwrap(), 0);
        assert_eq!(db.x_protein_lengths_i32(0, 2).unwrap(), vec![40, i32::MIN]);
        let blk = db
            .read_protein_search_block(BlockRange {
                volume: 0,
                first: 0,
                end: 2,
                first_ordinal: 0,
            })
            .unwrap();
        assert_eq!(blk.protein(0), &residues);
        assert_empty_sentinels(&blk, 1);

        // Check [2^31, 40] (sparse hole before the 40-residue sequence)
        let s1 = 1u32 + TWO_POW_31 + 1;
        let s2 = s1 + 41;
        write_v4_index(
            &root.join("mix1.pin"),
            SeqType::Protein,
            u64::from(TWO_POW_31) + 40,
            TWO_POW_31,
            &[1, s1, s2],
            None,
        );
        write_sparse_psq(
            &root.join("mix1.psq"),
            u64::from(s2),
            &[(u64::from(s1), &residues)],
        );
        std::fs::write(root.join("mix1.phr"), b"").unwrap();
        let db = SeqDb::open_search_in(b"mix1", SeqType::Protein, &path).unwrap();
        assert_eq!(db.max_length().unwrap(), 0);
        assert_eq!(db.x_protein_lengths_i32(0, 2).unwrap(), vec![i32::MIN, 40]);
        let blk = db
            .read_protein_search_block(BlockRange {
                volume: 0,
                first: 0,
                end: 2,
                first_ordinal: 0,
            })
            .unwrap();
        assert_empty_sentinels(&blk, 0);
        assert_eq!(blk.protein(1), &residues);

        // Check alias dba max_length == 40
        let db = SeqDb::open_search_in(b"dba", SeqType::Protein, &path).unwrap();
        assert_eq!(db.max_length().unwrap(), 40);

        // Check LENGTH 0 OID-0 fallback clamps negative protein length to -1
        let db = SeqDb::open_search_in(b"dbh_len0", SeqType::Protein, &path).unwrap();
        let stats = db.statistics().unwrap();
        assert_eq!(stats.setup_total, -1);
        assert_eq!(stats.setup_count, 1);

        // Check OIDLIST x_ScanTotals wraps Uint8 base_count, keeps longest=40, min_length=i32::MIN,
        // exact_totals matches, and scheduling included_length stays 40 (not 18 exabytes).
        let db = SeqDb::open_search_in(b"dba_ol", SeqType::Protein, &path).unwrap();
        let expected_total = 0u64
            .wrapping_add(i64::from(i32::MIN) as u64)
            .wrapping_add(40);
        assert_eq!(db.total_length(), expected_total);
        assert_eq!(db.max_length().unwrap(), 40);
        assert_eq!(db.min_length(), i32::MIN);
        assert_eq!(db.exact_totals().unwrap(), (expected_total, 40));
        assert_eq!(db.included_length().unwrap(), 40);
    }
}

#[test]
fn mt_negative_length_stop_and_irregular_nucleotide_ambiguity_offsets() {
    use crate::seqdb::{BlockRange, SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;

    let dir = TempDir::unique("mt-neg-amb-unit");
    let root: &std::path::Path = &dir;
    let path = SearchPath::new(root, None, None);

    // 1. Protein volume with non-ascending sequence offset at OID 2 (len = -10).
    write_v4_index(
        &root.join("pneg.pin"),
        SeqType::Protein,
        21,
        13,
        &[1, 6, 20, 11, 16],
        None,
    );
    write_sparse_psq(
        &root.join("pneg.psq"),
        20,
        &[(1, &[1, 2, 3, 4]), (11, &[5, 6, 7, 8])],
    );
    std::fs::write(root.join("pneg.phr"), b"").unwrap();

    let mut db = SeqDb::open_search_in(b"pneg", SeqType::Protein, &path).unwrap();
    let full = BlockRange {
        volume: 0,
        first: 0,
        end: 4,
        first_ordinal: 0,
    };
    let blk_1t = db.read_protein_search_block(full).unwrap();
    assert!(!blk_1t.stopped_at_negative());
    assert_eq!(blk_1t.len(), 4);
    assert_empty_sentinels(&blk_1t, 2);
    assert_eq!(blk_1t.protein(3), &[5, 6, 7, 8]);

    db.set_mt_stop_at_negative(true);
    let blk_mt = db.read_protein_search_block(full).unwrap();
    assert!(blk_mt.stopped_at_negative());
    assert_eq!(blk_mt.len(), 2);
    assert_eq!(blk_mt.protein(0), &[1, 2, 3, 4]);

    // 1b. Filtered protein DB where the negative-length OID (OID 2) is excluded by a list:
    // NCBI's `CSeqDBImpl::x_FillSeqBuffer` still stops at OID 2 before applying the OID bitmap.
    // Block 0 (OIDs 0..2) precedes the gap; block 1 (OID 3) checks its preceding gap [2..3) and
    // returns an empty stopped block.
    let mut fdb = SeqDb::open_search_in(b"pneg", SeqType::Protein, &path).unwrap();
    fdb.x_keep_oids(|oid| oid != 2);
    assert_eq!(fdb.num_seqs(), 3);
    fdb.set_mt_stop_at_negative(true);
    let r0 = fdb.next_block(0, 1 << 20).unwrap();
    let b0 = fdb.read_protein_search_block(r0).unwrap();
    assert!(!b0.stopped_at_negative());
    assert_eq!(b0.len(), 2);
    let r1 = fdb.next_block(r0.end_ordinal(), 1 << 20).unwrap();
    let b1 = fdb.read_protein_search_block(r1).unwrap();
    assert!(b1.stopped_at_negative());
    assert_eq!(b1.len(), 0);
    // Excluded negative OID preceding all included OIDs stops block 0 with 0 scanned ordinals.
    let mut fdb_after = SeqDb::open_search_in(b"pneg", SeqType::Protein, &path).unwrap();
    fdb_after.x_keep_oids(|oid| oid == 3);
    fdb_after.set_mt_stop_at_negative(true);
    let r_after = fdb_after.next_block(0, 1 << 20).unwrap();
    let b_after = fdb_after.read_protein_search_block(r_after).unwrap();
    assert!(b_after.stopped_at_negative());
    assert_eq!(b_after.len(), 0);

    // 1c. `start == 0` protein cases:
    // - `start = 0, next = 1` -> length 0: skipped, NOT a stop in MT mode.
    // - `start = 0, next = 0` -> length -1: negative stop in MT mode.
    // - `start = 0, next = 5` -> length 4 > 0: the copying readers read its residues from the
    //   file's first byte (blastdbcheck's length, the block); the search is refused
    //   (`Unsupported`: no byte before it for the leading sentinel of LOSAT's search block).
    write_v4_index(
        &root.join("pstart0_len0.pin"),
        SeqType::Protein,
        4,
        4,
        &[0, 1, 6],
        None,
    );
    write_sparse_psq(&root.join("pstart0_len0.psq"), 6, &[(1, &[1, 2, 3, 4])]);
    std::fs::write(root.join("pstart0_len0.phr"), b"").unwrap();
    let mut s0_len0 = SeqDb::open_search_in(b"pstart0_len0", SeqType::Protein, &path).unwrap();
    assert_eq!(
        s0_len0
            .protein_sequence_len_at(s0_len0.locate_oid(0).unwrap())
            .unwrap(),
        0
    );
    s0_len0.set_mt_stop_at_negative(true);
    let blk_s0_len0 = s0_len0
        .read_protein_search_block(BlockRange {
            volume: 0,
            first: 0,
            end: 2,
            first_ordinal: 0,
        })
        .unwrap();
    assert!(!blk_s0_len0.stopped_at_negative());
    assert_eq!(blk_s0_len0.len(), 2);
    assert_empty_sentinels(&blk_s0_len0, 0);
    assert_eq!(blk_s0_len0.protein(1), &[1, 2, 3, 4]);

    write_v4_index(
        &root.join("pstart0_pos.pin"),
        SeqType::Protein,
        4,
        4,
        &[0, 5],
        None,
    );
    write_sparse_psq(&root.join("pstart0_pos.psq"), 6, &[(0, &[1, 2, 3, 4])]);
    std::fs::write(root.join("pstart0_pos.phr"), b"").unwrap();
    let s0_pos = SeqDb::open_search_in(b"pstart0_pos", SeqType::Protein, &path).unwrap();
    assert_eq!(
        s0_pos
            .protein_sequence_len_at(s0_pos.locate_oid(0).unwrap())
            .unwrap(),
        4
    );
    assert_eq!(s0_pos.read_sequence(0).unwrap().protein(0), &[1, 2, 3, 4]);
    assert!(matches!(
        s0_pos.read_protein_search_sequence(0),
        Err(SeqDbError::Unsupported { .. })
    ));

    // 1d. Poked `start` past `.psq` EOF with non-positive length does not fail range checks before
    // skipping/stopping, matching NCBI pointer-arithmetic-only `x_GetSequence`.
    // OID 0: start=100_000, next=100_001 -> len=0 (skip, no stop);
    // OID 1: start=100_001, next=1 -> len=-100_001 (skip at 1t, stop at MT);
    // OID 2: start=1, next=6 -> len=4 (regular).
    write_v4_index(
        &root.join("ppast.pin"),
        SeqType::Protein,
        4,
        4,
        &[100_000, 100_001, 1, 6],
        None,
    );
    write_sparse_psq(&root.join("ppast.psq"), 6, &[(1, &[1, 2, 3, 4])]);
    std::fs::write(root.join("ppast.phr"), b"").unwrap();
    let mut ppast = SeqDb::open_search_in(b"ppast", SeqType::Protein, &path).unwrap();
    let ppast_range = BlockRange {
        volume: 0,
        first: 0,
        end: 3,
        first_ordinal: 0,
    };
    let ppast_1t = ppast.read_protein_search_block(ppast_range).unwrap();
    assert!(!ppast_1t.stopped_at_negative());
    assert_eq!(ppast_1t.len(), 3);
    assert!(ppast_1t.protein(0).is_empty());
    assert!(ppast_1t.protein(1).is_empty());
    assert_eq!(ppast_1t.protein(2), &[1, 2, 3, 4]);
    ppast.set_mt_stop_at_negative(true);
    let ppast_mt = ppast.read_protein_search_block(ppast_range).unwrap();
    assert!(ppast_mt.stopped_at_negative());
    assert_eq!(ppast_mt.len(), 1);

    // 2. Nucleotide volume with OID 0 regular (4 bases), OID 1 amb == start (len = -4),
    // OID 2 amb > next (reads 2 bytes past next, defers AMBIGUITY_DATA_ERROR), OID 3 regular.
    // seq_offsets = [0, 2, 4, 6, 8], amb = [2, 2, 8, 8, 8], nsq len = 8.
    write_v4_index(
        &root.join("nirr.nin"),
        SeqType::Nucleotide,
        16,
        4,
        &[0, 2, 4, 6, 8],
        Some(&[2, 2, 8, 8, 8]),
    );
    std::fs::write(
        root.join("nirr.nsq"),
        [0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00],
    )
    .unwrap();
    std::fs::write(root.join("nirr.nhr"), b"").unwrap();

    let mut ndb = SeqDb::open_search_in(b"nirr", SeqType::Nucleotide, &path).unwrap();
    assert_eq!(ndb.nucleotide_length_i64(0).unwrap(), 4);
    assert_eq!(ndb.nucleotide_length_i64(1).unwrap(), -4);
    assert_eq!(ndb.nucleotide_length_i64(2).unwrap(), 12);
    assert_eq!(
        ndb.nucleotide_sequence_or_null_i64_at(ndb.find_volume(0).unwrap())
            .unwrap(),
        Some(4)
    );
    assert_eq!(
        ndb.nucleotide_sequence_or_null_i64_at(ndb.find_volume(1).unwrap())
            .unwrap(),
        Some(-4)
    );
    assert!(ndb
        .nucleotide_ambiguity(2, RebuildDna::Na8)
        .unwrap_err()
        .is_ambiguity_data_error());

    let nrange = BlockRange {
        volume: 0,
        first: 0,
        end: 4,
        first_ordinal: 0,
    };
    let nblk_1t = ndb.read_nucleotide_search_block(nrange).unwrap();
    assert!(!nblk_1t.stopped_at_negative());
    assert_eq!(nblk_1t.len(), 4);
    assert_eq!(nblk_1t.nucleotide_len(1).unwrap(), 0);
    assert_eq!(nblk_1t.nucleotide_len(2).unwrap(), 12);
    assert!(nblk_1t
        .nucleotide_blastna(2)
        .unwrap_err()
        .is_ambiguity_data_error());

    ndb.set_mt_stop_at_negative(true);
    let nblk_mt = ndb.read_nucleotide_search_block(nrange).unwrap();
    assert!(nblk_mt.stopped_at_negative());
    assert_eq!(nblk_mt.len(), 1);

    // 2b. Filtered nucleotide DB where negative OID 1 is excluded still stops at block 1 (after
    // checking excluded gap [1..2)), and `exact_totals` sums signed `GetSeqLengthExact` lengths.
    let mut fndb = SeqDb::open_search_in(b"nirr", SeqType::Nucleotide, &path).unwrap();
    fndb.x_keep_oids(|oid| oid != 1);
    fndb.set_mt_stop_at_negative(true);
    let nr0 = fndb.next_block(0, 1 << 20).unwrap();
    let nb0 = fndb.read_nucleotide_search_block(nr0).unwrap();
    assert!(!nb0.stopped_at_negative());
    assert_eq!(nb0.len(), 1);
    let nr1 = fndb.next_block(nr0.end_ordinal(), 1 << 20).unwrap();
    let nb1 = fndb.read_nucleotide_search_block(nr1).unwrap();
    assert!(nb1.stopped_at_negative());
    assert_eq!(nb1.len(), 0);

    let mut fndb_all = SeqDb::open_search_in(b"nirr", SeqType::Nucleotide, &path).unwrap();
    fndb_all.x_keep_oids(|_| true);
    let (exact_total, exact_longest) = fndb_all.exact_totals().unwrap();
    let want_total = 0u64
        .wrapping_add(4)
        .wrapping_add((-4i64) as u64)
        .wrapping_add(12)
        .wrapping_add(4);
    assert_eq!((exact_total, exact_longest), (want_total, 12));

    // 2c. Poked nucleotide `start` past `.nsq` EOF with `whole_bytes < 0` and `last_pos` in-file:
    // NCBI reads only `file[start + whole_bytes]`, so `nucleotide_length_i64` and search block
    // reads cleanly stop/skip without checking `file[start]`.
    write_v4_index(
        &root.join("npast.nin"),
        SeqType::Nucleotide,
        4,
        4,
        &[100_000, 2, 4],
        Some(&[2, 4, 4]),
    );
    std::fs::write(root.join("npast.nsq"), [0u8; 4]).unwrap();
    std::fs::write(root.join("npast.nhr"), b"").unwrap();
    let mut npast = SeqDb::open_search_in(b"npast", SeqType::Nucleotide, &path).unwrap();
    // OID 0: whole_bytes = (2 - 100_000 - 1) = -99_999; last_pos = 100_000 + (-99_999) = 1.
    assert_eq!(npast.nucleotide_length_i64(0).unwrap(), -399_996);
    let npast_range = BlockRange {
        volume: 0,
        first: 0,
        end: 2,
        first_ordinal: 0,
    };
    let npast_1t = npast.read_nucleotide_search_block(npast_range).unwrap();
    assert!(!npast_1t.stopped_at_negative());
    assert_eq!(npast_1t.len(), 2);
    assert_eq!(npast_1t.nucleotide_len(0).unwrap(), 0);
    assert_eq!(npast_1t.nucleotide_len(1).unwrap(), 4);
    npast.set_mt_stop_at_negative(true);
    let npast_mt = npast.read_nucleotide_search_block(npast_range).unwrap();
    assert!(npast_mt.stopped_at_negative());
    assert_eq!(npast_mt.len(), 0);

    // 2d. Excluded nucleotide OID whose last-byte offset lies past the mapped 4 KiB page with
    // positive `whole_bytes` below 2^29 must fail the MT gap check because NCBI reads that tail
    // byte for every OID it scans (`seqdbvol.cpp:1835`).
    write_v4_index(
        &root.join("npast_excl.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[10_000, 0, 2],
        Some(&[10_002, 2, 2]),
    );
    std::fs::write(root.join("npast_excl.nsq"), [0u8; 4]).unwrap();
    std::fs::write(root.join("npast_excl.nhr"), b"").unwrap();
    let mut npast_excl = SeqDb::open_search_in(b"npast_excl", SeqType::Nucleotide, &path).unwrap();
    npast_excl.x_keep_oids(|oid| oid == 1);
    npast_excl.set_mt_stop_at_negative(true);
    let r_excl = npast_excl.next_block(0, 1 << 20).unwrap();
    let err_excl = npast_excl.read_nucleotide_search_block(r_excl).unwrap_err();
    assert!(
        matches!(
            &err_excl,
            SeqDbError::Format { message, .. }
                if message == "byte range 10001..10002 passes the end of the file (4 bytes)"
        ),
        "2d: {err_excl:?}"
    );

    // 3. Nucleotide volume with amb[0] == 0 -> reads before mmap -> NcbiCrashes refusal.
    write_v4_index(
        &root.join("namb0.nin"),
        SeqType::Nucleotide,
        4,
        4,
        &[0, 2],
        Some(&[0, 2]),
    );
    std::fs::write(root.join("namb0.nsq"), [0u8; 2]).unwrap();
    std::fs::write(root.join("namb0.nhr"), b"").unwrap();
    let zdb = SeqDb::open_search_in(b"namb0", SeqType::Nucleotide, &path).unwrap();
    assert!(matches!(
        zdb.nucleotide_length_i64(0),
        Err(SeqDbError::NcbiCrashes { .. })
    ));
    assert!(matches!(
        zdb.read_nucleotide_search_sequence(0),
        Err(SeqDbError::NcbiCrashes { .. })
    ));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1838
/// The excluded OIDs after the last included one: NCBI's multithreaded DB-split scan of a
/// list-filtered database reads them up to the iteration range's end, stopping at the first
/// negative length, and its read of a nucleotide's last byte past the mapping crashes. The block
/// that holds the last included OID returns that read's error (LOSAT's refusal); a list that
/// includes no OID gets it from `mt_check_scan_without_blocks`. Without the multithreaded stop
/// (1 thread, `-mt_mode 1`) nothing past the included OIDs is read.
#[test]
fn mt_scan_reads_the_excluded_oids_after_the_last_included_one() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;

    let dir = TempDir::unique("mt-tail-excl-unit");
    let root: &std::path::Path = &dir;
    let path = SearchPath::new(root, None, None);
    let past_end = |err: &SeqDbError, range: &str, len: u64| {
        let want = format!("byte range {range} passes the end of the file ({len} bytes)");
        matches!(err, SeqDbError::Format { message, .. } if *message == want)
    };

    // 1. OID 0 regular (bytes 0..2); OID 1 (start 2, amb 10_002): `whole_bytes` 9_999, last byte
    // 10_001, past the 4-byte `.nsq` and its mapped page.
    write_v4_index(
        &root.join("ntail.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[0, 2, 4],
        Some(&[2, 10_002, 4]),
    );
    std::fs::write(root.join("ntail.nsq"), [0u8; 4]).unwrap();
    std::fs::write(root.join("ntail.nhr"), b"").unwrap();
    let open = || SeqDb::open_search_in(b"ntail", SeqType::Nucleotide, &path).unwrap();

    let mut db = open();
    db.x_keep_oids(|oid| oid == 0);
    let range = db.next_block(0, 1 << 20).unwrap();
    assert_eq!(range.end_ordinal(), db.num_seqs());
    let at_1t = db.read_nucleotide_search_block(range).unwrap();
    assert!(!at_1t.stopped_at_negative());
    assert_eq!(at_1t.len(), 1);
    db.mt_check_scan_without_blocks().unwrap();
    db.set_mt_stop_at_negative(true);
    let err = db.read_nucleotide_search_block(range).unwrap_err();
    assert!(past_end(&err, "10001..10002", 4), "1: {err:?}");
    let mut kept = Vec::new();
    let err = db
        .x_read_nucleotide_stage_block(range, Some((1_250_001, || true)), Some(&mut kept))
        .unwrap_err();
    assert!(past_end(&err, "10001..10002", 4), "1 (into): {err:?}");
    // The list includes OID 0, so the block holds the check, not the scan without blocks.
    db.mt_check_scan_without_blocks().unwrap();

    // 2. A list that includes no OID: no block, but the scan reads OIDs 0 and 1.
    let mut none = open();
    none.x_keep_oids(|_| false);
    assert_eq!(none.num_seqs(), 0);
    assert!(none.next_block(0, 1 << 20).is_none());
    none.mt_check_scan_without_blocks().unwrap();
    none.set_mt_stop_at_negative(true);
    let err = none.mt_check_scan_without_blocks().unwrap_err();
    assert!(past_end(&err, "10001..10002", 4), "2: {err:?}");
    // Without a list there is no scan without blocks to check.
    let mut whole = open();
    whole.set_mt_stop_at_negative(true);
    whole.mt_check_scan_without_blocks().unwrap();

    // 3. A negative length before the bad OID ends NCBI's scan there: OID 1 (amb == start,
    // `whole_bytes` -1) stops it before OID 2 (last byte 10_003). The block is not stopped (the
    // negative length is past its OIDs).
    write_v4_index(
        &root.join("ntailneg.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[0, 2, 4, 6],
        Some(&[2, 2, 10_004, 6]),
    );
    std::fs::write(root.join("ntailneg.nsq"), [0u8; 6]).unwrap();
    std::fs::write(root.join("ntailneg.nhr"), b"").unwrap();
    let mut neg = SeqDb::open_search_in(b"ntailneg", SeqType::Nucleotide, &path).unwrap();
    neg.x_keep_oids(|oid| oid == 0);
    neg.set_mt_stop_at_negative(true);
    let range = neg.next_block(0, 1 << 20).unwrap();
    let block = neg.read_nucleotide_search_block(range).unwrap();
    assert!(!block.stopped_at_negative());
    assert_eq!(block.len(), 1);
    let mut neg_none = SeqDb::open_search_in(b"ntailneg", SeqType::Nucleotide, &path).unwrap();
    neg_none.x_keep_oids(|_| false);
    neg_none.set_mt_stop_at_negative(true);
    neg_none.mt_check_scan_without_blocks().unwrap();

    // 4. A last block that stops at a negative length inside it reads nothing after it: OID 1
    // stops the block of OIDs 0..3 before the excluded OID 3 (last byte 10_005).
    write_v4_index(
        &root.join("ntailstop.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[0, 2, 4, 6, 8],
        Some(&[2, 2, 6, 10_006, 8]),
    );
    std::fs::write(root.join("ntailstop.nsq"), [0u8; 8]).unwrap();
    std::fs::write(root.join("ntailstop.nhr"), b"").unwrap();
    let mut stop = SeqDb::open_search_in(b"ntailstop", SeqType::Nucleotide, &path).unwrap();
    stop.x_keep_oids(|oid| oid != 3);
    stop.set_mt_stop_at_negative(true);
    let range = stop.next_block(0, 1 << 20).unwrap();
    assert_eq!(range.end_ordinal(), 3);
    let block = stop.read_nucleotide_search_block(range).unwrap();
    assert!(block.stopped_at_negative());
    assert_eq!(block.len(), 1);

    // 5. PD-LOSAT-NCBI-DEFECTS approved exception 38 (Q-D2-PASTEND=A): an alias `FIRST_OID`/
    // `LAST_OID` range never reads the OID at or past the range's exclusive end `E`, in either
    // volume 0 or a later volume, for nucleotide or protein databases.
    // 5a. Single volume (`ntail`, 2 OIDs; OID 1 has last byte 10_001 past `.nsq`): alias range
    // `FIRST_OID 1 / LAST_OID 1` (`0..1`, ending inside volume 0) does not read OID 1.
    std::fs::write(
        root.join("ntail_r1.nal"),
        "TITLE r1\nDBLIST ntail\nFIRST_OID 1\nLAST_OID 1\n",
    )
    .unwrap();
    let mut r1 = SeqDb::open_search_in(b"ntail_r1", SeqType::Nucleotide, &path).unwrap();
    r1.set_mt_stop_at_negative(true);
    let range = r1.next_block(0, 1 << 20).unwrap();
    assert_eq!(range.end_ordinal(), 1);
    let block = r1.read_nucleotide_search_block(range).unwrap();
    assert!(!block.stopped_at_negative());
    assert_eq!(block.len(), 1);

    // 5b. Multi-volume (`nv0` 2 healthy OIDs + `nv1` 3 OIDs where OID 1 [DB OID 3, at E] and
    // OID 2 [DB OID 4, past E] have last byte past `.nsq`): alias `FIRST_OID 1 / LAST_OID 3`
    // (`0..3`, ending inside `nv1`) reads neither DB OID 3 nor DB OID 4.
    write_v4_index(
        &root.join("nv0.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[0, 2, 4],
        Some(&[2, 4, 4]),
    );
    std::fs::write(root.join("nv0.nsq"), [0u8; 4]).unwrap();
    std::fs::write(root.join("nv0.nhr"), b"").unwrap();
    write_v4_index(
        &root.join("nv1.nin"),
        SeqType::Nucleotide,
        12,
        4,
        &[0, 2, 4, 6],
        Some(&[2, 10_004, 10_006, 6]),
    );
    std::fs::write(root.join("nv1.nsq"), [0u8; 6]).unwrap();
    std::fs::write(root.join("nv1.nhr"), b"").unwrap();
    std::fs::write(
        root.join("nmv_r3.nal"),
        "TITLE mv\nDBLIST nv0 nv1\nFIRST_OID 1\nLAST_OID 3\n",
    )
    .unwrap();
    let mut mv = SeqDb::open_search_in(b"nmv_r3", SeqType::Nucleotide, &path).unwrap();
    mv.set_mt_stop_at_negative(true);
    let mut ord = 0;
    let mut seen = 0;
    while let Some(range) = mv.next_block(ord, 1 << 20) {
        let block = mv.read_nucleotide_search_block(range).unwrap();
        assert!(!block.stopped_at_negative());
        seen += block.len();
        ord = range.end_ordinal();
    }
    assert_eq!(seen, 3);

    // 5c. Multi-volume protein (`pv0` 2 OIDs + `pv1` 2 OIDs with missing `pv1.psq`): alias
    // `FIRST_OID 1 / LAST_OID 1` (`0..1`, ending inside `pv0`) and `FIRST_OID 1 / LAST_OID 2`
    // (`0..2`, ending at `pv0`'s end) neither read past `end` nor open `pv1.psq`.
    write_v4_index(
        &root.join("pv0.pin"),
        SeqType::Protein,
        8,
        4,
        &[1, 6, 11],
        None,
    );
    write_sparse_psq(
        &root.join("pv0.psq"),
        11,
        &[(1, &[1, 2, 3, 4]), (6, &[5, 6, 7, 8])],
    );
    std::fs::write(root.join("pv0.phr"), b"").unwrap();
    write_v4_index(
        &root.join("pv1.pin"),
        SeqType::Protein,
        8,
        4,
        &[1, 6, 11],
        None,
    );
    std::fs::write(root.join("pv1.phr"), b"").unwrap();
    for (alias, last_oid) in [("pmv_r1", 1u32), ("pmv_r2", 2)] {
        std::fs::write(
            root.join(format!("{alias}.pal")),
            format!("TITLE {alias}\nDBLIST pv0 pv1\nFIRST_OID 1\nLAST_OID {last_oid}\n"),
        )
        .unwrap();
        let mut pdb = SeqDb::open_search_in(alias.as_bytes(), SeqType::Protein, &path).unwrap();
        pdb.set_mt_stop_at_negative(true);
        let range = pdb.next_block(0, 1 << 20).unwrap();
        assert_eq!(range.end_ordinal(), last_oid);
        let block = pdb.read_protein_search_block(range).unwrap();
        assert!(!block.stopped_at_negative());
        assert_eq!(block.len(), last_oid as usize);
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1841
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:684-710
/// A sequence file of no bytes maps a null pointer: the multithreaded scan stops at a first
/// sequence that starts at offset 0 (its length is -1), and NCBI crashes on any other start (the
/// refusal), as it does at one thread. A block after the scan's stop opens no file of its
/// volume, so a missing sequence file there fails nothing.
#[test]
fn mt_scan_stops_at_an_empty_sequence_file_and_before_a_missing_one() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;

    let dir = TempDir::unique("mt-empty-seq-file");
    let root: &std::path::Path = &dir;
    let path = SearchPath::new(root, None, None);
    let write = |name: &str, seq: &[u32], amb: &[u32], nsq: Option<&[u8]>| {
        write_v4_index(
            &root.join(format!("{name}.nin")),
            SeqType::Nucleotide,
            8,
            4,
            seq,
            Some(amb),
        );
        if let Some(bytes) = nsq {
            std::fs::write(root.join(format!("{name}.nsq")), bytes).unwrap();
        }
        std::fs::write(root.join(format!("{name}.nhr")), b"").unwrap();
    };
    for (name, seq, stops) in [("ezero", [0u32, 2, 4], true), ("eone", [1u32, 3, 5], false)] {
        write(name, &seq, &[seq[1], seq[2], seq[2]], Some(b""));
        for mt in [true, false] {
            let mut db =
                SeqDb::open_search_in(name.as_bytes(), SeqType::Nucleotide, &path).unwrap();
            db.set_mt_stop_at_negative(mt);
            let range = db.next_block(0, 1 << 20).unwrap();
            match db.read_nucleotide_search_block(range) {
                Ok(block) => {
                    assert!(mt && stops, "{name} mt {mt}");
                    assert!(block.stopped_at_negative());
                    assert_eq!(block.len(), 0);
                }
                Err(error) => {
                    assert!(!(mt && stops), "{name} mt {mt}: {error:?}");
                    // NCBI's crash: a read of a sequence of the empty file.
                    assert!(
                        matches!(
                            error,
                            SeqDbError::NcbiCrashes { .. } | SeqDbError::Format { .. }
                        ),
                        "{name} mt {mt}: {error:?}"
                    );
                }
            }
        }
    }
    // `w0`'s OID 1 (excluded) has the signed length -4; `w1` has no sequence file.
    write("w0", &[0, 2, 4], &[2, 2, 4], Some(&[0u8; 4]));
    write("w1", &[0, 2, 4], &[2, 4, 4], None);
    std::fs::write(root.join("wp.nal"), "TITLE wp\nDBLIST w0 w1\n").unwrap();
    for mt in [true, false] {
        let mut db = SeqDb::open_search_in(b"wp", SeqType::Nucleotide, &path).unwrap();
        db.x_keep_oids(|oid| oid != 1);
        db.set_mt_stop_at_negative(mt);
        let mut first = 0;
        let mut stopped = false;
        let mut failed = false;
        while let Some(range) = db.next_block(first, 1 << 20) {
            first = range.end_ordinal();
            match db.read_nucleotide_search_block(range) {
                Ok(block) => stopped |= block.stopped_at_negative(),
                Err(_) => failed = true,
            }
        }
        // The scan stops before `w1` and completes; one thread reads `w1` and fails on it.
        assert_eq!((stopped, failed), (mt, !mt), "mt {mt}");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1783-1838
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375-378
/// A block of sequences that read nothing of a sequence file of no bytes: a nucleotide at offset
/// 0 (the null pointer's length -1) and a protein of length -1 or 0 (its length comes from the
/// index). The multithreaded scan stops at a negative length; one thread reads the block (the
/// engine skips each such entry). A protein of positive length reads the empty file, NCBI's
/// crash (the refusal).
#[test]
fn empty_sequence_file_block_of_sequences_that_read_nothing() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;

    let dir = TempDir::unique("empty-seq-file-unread");
    let root: &std::path::Path = &dir;
    let path = SearchPath::new(root, None, None);
    write_v4_index(
        &root.join("nz.nin"),
        SeqType::Nucleotide,
        8,
        4,
        &[0, 2],
        Some(&[2, 2]),
    );
    std::fs::write(root.join("nz.nsq"), b"").unwrap();
    std::fs::write(root.join("nz.nhr"), b"").unwrap();
    // (database, sequence offsets, the multithreaded scan stops, one thread fails)
    for (name, seq, mt_stops, fails) in [
        ("pneg", &[1u32, 1][..], true, false),
        ("pzero", &[1, 2][..], false, false),
        ("ppos", &[1, 1, 5][..], true, true),
    ] {
        write_v4_index(
            &root.join(format!("{name}.pin")),
            SeqType::Protein,
            8,
            4,
            seq,
            None,
        );
        std::fs::write(root.join(format!("{name}.psq")), b"").unwrap();
        std::fs::write(root.join(format!("{name}.phr")), b"").unwrap();
        for mt in [true, false] {
            let mut db = SeqDb::open_search_in(name.as_bytes(), SeqType::Protein, &path).unwrap();
            db.set_mt_stop_at_negative(mt);
            let range = db.next_block(0, 1 << 20).unwrap();
            match db.read_protein_search_block(range) {
                Ok(block) => {
                    assert!(mt || !fails, "{name} mt {mt}");
                    let stops = mt && mt_stops;
                    assert_eq!(block.stopped_at_negative(), stops, "{name} mt {mt}");
                    assert_eq!(block.len(), if stops { 0 } else { seq.len() - 1 });
                }
                Err(error) => {
                    assert!(!mt && fails, "{name} mt {mt}: {error:?}");
                    assert!(
                        matches!(error, SeqDbError::NcbiCrashes { .. }),
                        "{name}: {error:?}"
                    );
                }
            }
        }
        // The length of OID 0 comes from the index (-1 or 0) and reads nothing.
        let db = SeqDb::open_search_in(name.as_bytes(), SeqType::Protein, &path).unwrap();
        let volume = &db.volumes()[0];
        let length = seq[1] as i32 - 1 - seq[0] as i32;
        assert_eq!(volume.protein_sequence_len_i32(0).unwrap(), length);
        volume.check_protein_range(0).unwrap();
        if fails {
            assert!(matches!(
                volume.protein_sequence_len_i32(1),
                Err(SeqDbError::NcbiCrashes { .. })
            ));
            assert!(volume.check_protein_range(1).is_err());
        }
    }
    for mt in [true, false] {
        let mut db = SeqDb::open_search_in(b"nz", SeqType::Nucleotide, &path).unwrap();
        db.set_mt_stop_at_negative(mt);
        let range = db.next_block(0, 1 << 20).unwrap();
        let block = db.read_nucleotide_search_block(range).unwrap();
        assert_eq!(block.stopped_at_negative(), mt);
        assert_eq!(block.len(), if mt { 0 } else { 1 });
    }
    // The readers of the letters take `x_GetSequence`'s length (-1 at offset 0); the exact
    // length (`GetSeqLengthExact`) copies a byte out of the empty file, NCBI's crash.
    let db = SeqDb::open_search_in(b"nz", SeqType::Nucleotide, &path).unwrap();
    let volume = &db.volumes()[0];
    assert_eq!(volume.nucleotide_sequence_or_null_i64(0, 0).unwrap(), None);
    assert_eq!(volume.nucleotide_letters_len(0, 0).unwrap(), -1);
    assert_eq!(
        volume
            .nucleotide_ambiguity(0, 0, RebuildDna::Na8)
            .unwrap()
            .length,
        0
    );
    assert!(matches!(
        volume.nucleotide_length_i64(0, 0),
        Err(SeqDbError::NcbiCrashes { .. })
    ));
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
/// Decision D-LS-AMB (line RG-D2, Owner-delegated 2026-11-30): an entry's offset is the stored
/// one where it lies inside the sequence, NCBI's `Int4` elsewhere. A run at base 2^31 + 8 of a
/// sequence of 2^31 + 100 bases is read there by both rebuilds; in a sequence of 1000 bases the
/// same entry is NCBI's negative offset (`Na8` skips it, `Na4` writes before its buffer), and an
/// offset at or past the sequence's end is NCBI's whatever the length.
#[test]
fn an_entry_inside_a_long_sequence_is_read_at_its_stored_offset() {
    use super::{ambiguity_entry, x_decode_ambiguity_runs};
    const P31: u32 = 1 << 31;
    let long = u64::from(P31) + 100;
    let mut words = vec![0x8000_0000 | 4];
    words.extend(new_entry(15, 6, 10));
    words.extend(new_entry(3, 4, (P31 + 8) as i32));
    let end = long as usize;
    let run = |offset, length, ncbi4na| AmbiguityRun {
        offset,
        length,
        ncbi4na,
    };
    for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
        assert_eq!(
            x_decode_ambiguity_runs(&words, rebuild, end, long),
            Ok((vec![run(10, 6, 15), run(P31 + 8, 4, 3)], None)),
            "{rebuild:?}"
        );
    }
    // A region that ends before the run (`Na8` stops at it).
    assert_eq!(
        x_decode_ambiguity_runs(&words, RebuildDna::Na8, 1000, long),
        Ok((vec![run(10, 6, 15)], None))
    );
    // The same entry in a short sequence: NCBI's negative offset.
    assert_eq!(
        ambiguity_entry(&words, 3, true, 1000),
        (3, 4, i64::from((P31 + 8) as i32))
    );
    assert_eq!(
        x_decode_ambiguity_runs(&words, RebuildDna::Na8, 1000, 1000),
        Ok((vec![run(10, 6, 15)], None))
    );
    assert!(x_decode_ambiguity_runs(&words, RebuildDna::Na4, 1000, 1000).is_err());
    // At the boundaries of the stored offsets: inside below the length, NCBI's at or past it.
    for (offset, length, position) in [
        (P31 - 1, u64::from(P31), i64::from(P31 - 1)),
        (P31, u64::from(P31), i64::from(i32::MIN)),
        (P31, u64::from(P31) + 1, i64::from(P31)),
        (u32::MAX, u64::from(u32::MAX), -1),
        (u32::MAX, 1 << 32, i64::from(u32::MAX)),
        (u32::MAX, (1 << 33) + 5, i64::from(u32::MAX)),
    ] {
        let entry = [3 << 28, offset];
        assert_eq!(
            ambiguity_entry(&entry, 0, true, length).2,
            position,
            "{offset} in {length}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:728-786
/// D-LS-AMB's placement is chosen once per sequence (`x_decode_ambiguity_runs`). Of a sequence
/// of 2^31 bases or fewer, the instance that reads every offset as NCBI's `Int4` gives the runs
/// of the one that compares each offset with the length (and the chosen one gives them too), for
/// the offsets 0, 2^31 - 1, 2^31, 2^32 - 1, one below the length, one at it and one past it, by
/// both rebuilds, of the whole sequence and of a region that ends early, with the data whole and
/// shorter than their count. A sequence longer than 2^31 bases still reads an offset of 2^31 or
/// more below its length where it is stored, which the `Int4` instance would not.
#[test]
fn a_short_sequence_places_its_entries_as_a_long_one_would() {
    use super::{x_decode_ambiguity_runs, x_decode_placed_ambiguity_runs as placed};
    const P31: u32 = 1 << 31;
    for length in [1, 7, 1000, u64::from(P31) - 1, u64::from(P31)] {
        let (below, at, past) = ((length - 1) as u32, length as u32, (length + 1) as u32);
        for offset in [0, P31 - 1, P31, u32::MAX, below, at, past] {
            let entry = new_entry(3, 4, offset as i32);
            // A count of 4 words where 2 are held: the read past the data.
            for count in [2, 4] {
                let words = [0x8000_0000 | count, entry[0], entry[1]];
                let whole = length as usize;
                for (rebuild, end) in [
                    (RebuildDna::Na8, whole),
                    (RebuildDna::Na8, whole.div_ceil(2)),
                    (RebuildDna::Na4, whole),
                ] {
                    let int4 = placed::<false>(&words, rebuild, end, length);
                    let case = format!("{offset} in {length}, count {count}, {rebuild:?} to {end}");
                    assert_eq!(placed::<true>(&words, rebuild, end, length), int4, "{case}");
                    let chosen = x_decode_ambiguity_runs(&words, rebuild, end, length);
                    assert_eq!(chosen, int4, "{case}");
                }
            }
        }
    }
    for (offset, length) in [
        (P31, u64::from(P31) + 1),
        (u32::MAX, 1 << 32),
        (u32::MAX, (1 << 33) + 5),
    ] {
        let entry = new_entry(3, 1, offset as i32);
        let words = [0x8000_0002, entry[0], entry[1]];
        let end = length as usize;
        let run = AmbiguityRun {
            offset,
            length: 1,
            ncbi4na: 3,
        };
        for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
            assert_eq!(
                x_decode_ambiguity_runs(&words, rebuild, end, length),
                Ok((vec![run], None)),
                "{offset} in {length}, {rebuild:?}"
            );
        }
        assert_eq!(
            placed::<false>(&words, RebuildDna::Na8, end, length),
            Ok((Vec::new(), None))
        );
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1833-1838
/// The stored length that places a block's ambiguity entries (D-LS-AMB): its letters' one, 0
/// for letters of no byte (NCBI's negative length: every offset is its `Int4`, so `Na8` skips a
/// run stored at base 2^31 + 8). A block that held the ambiguity data only (no read makes one: the
/// test is of the length's function) would place the entries of a sequence of 2^31 - 1 bases or
/// fewer where its letters do.
#[test]
fn a_block_of_ambiguity_data_only_places_entries_as_its_letters_would() {
    use super::stored_bases;
    assert_eq!(stored_bases(0, None), 0);
    assert_eq!(stored_bases(2, Some(0xBD)), 5);
    assert_eq!(stored_bases(3, Some(0xBC)), 8);
    let block = |letters: &[u8], words: &[u32]| {
        let mut data = letters.to_vec();
        data.extend(words.iter().flat_map(|word| word.to_be_bytes()));
        SequenceBlock {
            seqtype: SeqType::Nucleotide,
            first_ordinal: 0,
            first_oid: 0,
            path: std::path::PathBuf::from("test.nsq"),
            seq_offsets: vec![0, data.len() as u32],
            amb_offsets: vec![letters.len() as u32],
            data,
            data_start: 0,
            stopped_at_negative: false,
            amb_error: None,
        }
    };
    let run = |offset, length, ncbi4na| AmbiguityRun {
        offset,
        length,
        ncbi4na,
    };
    // Two runs inside 8 bases: the same runs with the letters and without them.
    let mut words = vec![0x8000_0000 | 4];
    words.extend(new_entry(15, 3, 2));
    words.extend(new_entry(3, 2, 6));
    for rebuild in [RebuildDna::Na8, RebuildDna::Na4] {
        let runs = vec![run(2, 3, 15), run(6, 2, 3)];
        let letters = block(&[0x1B, 0x1B, 0xBC], &words);
        assert_eq!(letters.ambiguity_runs(0, rebuild, 8).unwrap(), runs);
        assert_eq!(
            block(&[], &words).ambiguity_runs(0, rebuild, 8).unwrap(),
            runs
        );
    }
    // Letters of no byte: the entry stored at 2^31 + 8 is NCBI's negative offset, which `Na8`
    // skips.
    const P31: u32 = 1 << 31;
    let mut words = vec![0x8000_0000 | 4];
    words.extend(new_entry(15, 6, 10));
    words.extend(new_entry(3, 4, (P31 + 8) as i32));
    assert_eq!(
        block(&[], &words)
            .ambiguity_runs(0, RebuildDna::Na8, P31 as usize + 100)
            .unwrap(),
        vec![run(10, 6, 15)]
    );
}

// PS8a-3c: `SeqDb::x_read_sequence_pooled` reads what `read_sequence` reads, with its errors; on
// 64-bit glibc, a protein whose block holds `X_MAPPED_FROM` bytes or more takes a mapped buffer of
// `X_BYTES` that returns to the pool's idle list when dropped, while a shorter one uses a normal
// buffer that does not enter the pool.
#[test]
fn pooled_sequence_read_matches_read_sequence_and_returns_long_buffer_to_pool() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;
    use crate::utils::x_mapped::{
        x_mapped_capacity, x_pool_idle_bytes, X_BYTES, X_MAPPED_ALLOCATOR, X_MAPPED_FROM,
    };

    let dir = TempDir::unique("x-read-into-pool");
    let root: &std::path::Path = &dir;
    let long = X_MAPPED_FROM as u32 + 1000;
    let letters: Vec<u8> = (0..long).map(|i| 1 + (i % 24) as u8).collect();
    let short = [5u8; 40];
    let second = 42u32;
    let end = second + long + 1;
    write_v4_index(
        &root.join("lp.pin"),
        SeqType::Protein,
        u64::from(40 + long),
        long,
        &[1, second, end],
        None,
    );
    write_sparse_psq(
        &root.join("lp.psq"),
        u64::from(end),
        &[(1, &short), (u64::from(second), &letters)],
    );
    std::fs::write(root.join("lp.phr"), b"").unwrap();
    let path = SearchPath::new(root, None, None);
    let db = SeqDb::open_search_in(b"lp", SeqType::Protein, &path).unwrap();

    // Short protein: exact buffer, never enters `X_BYTES`.
    let new_short = db.read_sequence(0).unwrap();
    let pooled_short = db.x_read_sequence_pooled(0).unwrap();
    assert_eq!(pooled_short.len(), 1);
    assert_eq!(
        pooled_short.protein_with_sentinels(0),
        new_short.protein_with_sentinels(0)
    );
    assert_eq!(pooled_short.data.capacity(), new_short.data.capacity());
    let short_addr = pooled_short.data.as_ptr() as usize;
    drop(pooled_short);
    assert!(!X_BYTES.contains_idle(short_addr));

    // Long protein: matches `read_sequence`, takes mapped capacity on 64-bit glibc, and enters
    // `X_BYTES`'s idle list when dropped (not merely freed).
    let new_long = db.read_sequence(1).unwrap();
    let pooled_long = db.x_read_sequence_pooled(1).unwrap();
    assert_eq!(pooled_long.len(), 1);
    assert_eq!(
        pooled_long.protein_with_sentinels(0),
        new_long.protein_with_sentinels(0)
    );
    // At least the capacity of a new mapped buffer: an idle buffer another test gave back may be
    // larger.
    let long_bytes = long as usize + 2;
    assert!(pooled_long.data.capacity() >= x_mapped_capacity(long_bytes, 1));
    if X_MAPPED_ALLOCATOR && x_pool_idle_bytes() >= long_bytes {
        let addr = pooled_long.data.as_ptr() as usize;
        drop(pooled_long);
        // Retry briefly in case a parallel test drained `X_BYTES` in between.
        let mut entered_pool = X_BYTES.contains_idle(addr);
        for _ in 0..3 {
            if entered_pool {
                break;
            }
            let next = db.x_read_sequence_pooled(1).unwrap();
            let next_addr = next.data.as_ptr() as usize;
            drop(next);
            entered_pool = X_BYTES.contains_idle(next_addr);
        }
        assert!(
            entered_pool,
            "long pooled block must reach X_BYTES idle list"
        );
        let reused = db.x_read_sequence_pooled(1).unwrap();
        assert_eq!(reused.protein(0), &letters[..]);
    } else {
        drop(pooled_long);
    }

    assert_eq!(db.read_sequence(1).unwrap().protein(0), &letters[..]);
    assert!(matches!(
        db.x_read_sequence_pooled(2),
        Err(SeqDbError::Range(_))
    ));
}

// `SequenceBlock::x_into_protein_between` gives a protein's residues between two given sentinel
// bytes in the read's own buffer (`SeqDb::x_read_sequence_into` into a buffer of exactly the
// residues and two bytes keeps its address and capacity: no copy), whatever bytes the file holds
// around them; where the residues start the file (no byte before them) it moves them one byte up,
// in place when the buffer has room for it. `SeqDb::x_read_protein_head` gives the first `end` of
// them (all where there are fewer) between two given sentinels in a new buffer of exactly those
// bytes, or of `least` residues and the two bytes where that is more (not one of the pool's, whose
// buffers are whole pages), with the protein's number of residues.
#[test]
fn protein_between_sentinels_keeps_the_read_buffer() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;
    use crate::utils::x_mapped::X_MAPPED_FROM;

    let dir = TempDir::unique("x-protein-between");
    let root: &std::path::Path = &dir;
    let long = X_MAPPED_FROM as u32 + 1000;
    let letters: Vec<u8> = (0..long).map(|i| 1 + (i % 24) as u8).collect();
    let short = [5u8; 40];
    let second = 42u32;
    let end = second + long + 1;
    write_v4_index(
        &root.join("lb.pin"),
        SeqType::Protein,
        u64::from(40 + long),
        long,
        &[1, second, end],
        None,
    );
    write_sparse_psq(
        &root.join("lb.psq"),
        u64::from(end),
        &[(1, &short), (u64::from(second), &letters)],
    );
    std::fs::write(root.join("lb.phr"), b"").unwrap();
    let path = SearchPath::new(root, None, None);
    let db = SeqDb::open_search_in(b"lb", SeqType::Protein, &path).unwrap();
    let between = |residues: &[u8], sentinel: u8| -> Vec<u8> {
        let mut bytes = vec![sentinel];
        bytes.extend_from_slice(residues);
        bytes.push(sentinel);
        bytes
    };
    for (ordinal, residues) in [(0, &short[..]), (1, &letters[..])] {
        let mut buffer = Vec::with_capacity(residues.len() + 2);
        let addr = buffer.as_ptr() as usize;
        let block = db.x_read_sequence_into(ordinal, &mut buffer).unwrap();
        let bytes = block.x_into_protein_between(30);
        assert_eq!(bytes, between(residues, 30), "ordinal {ordinal}");
        assert_eq!(
            (bytes.as_ptr() as usize, bytes.capacity()),
            (addr, residues.len() + 2),
            "ordinal {ordinal}: the read's own buffer"
        );
    }
    for (ordinal, residues) in [(0, &short[..]), (1, &letters[..])] {
        for end in [0, 1, 39, residues.len(), residues.len() + 7, usize::MAX] {
            let kept = residues.len().min(end);
            for least in [0, kept, end.min(residues.len() + 9)] {
                let (bytes, count) = db.x_read_protein_head(ordinal, end, (30, least)).unwrap();
                assert_eq!(
                    bytes.capacity(),
                    kept.max(least) + 2,
                    "ordinal {ordinal}, end {end}, least {least}: exactly its bytes"
                );
                assert_eq!(
                    (bytes, count),
                    (between(&residues[..kept], 30), residues.len()),
                    "ordinal {ordinal}, end {end}, least {least}: the first letters"
                );
            }
        }
    }
    assert!(matches!(
        db.x_read_protein_head(2, 1, (0, 0)),
        Err(SeqDbError::Range(_))
    ));
    // Residues that start the file: no byte before them.
    let block = |data: Vec<u8>| SequenceBlock {
        seqtype: SeqType::Protein,
        first_ordinal: 0,
        first_oid: 0,
        path: std::path::PathBuf::from("test.psq"),
        data,
        data_start: 0,
        seq_offsets: vec![0, 4],
        amb_offsets: vec![4],
        stopped_at_negative: false,
        amb_error: None,
    };
    assert_eq!(
        block(vec![3, 4, 5, 9]).x_into_protein_between(0),
        vec![0, 3, 4, 5, 0]
    );
    let mut roomy = Vec::with_capacity(5);
    roomy.extend_from_slice(&[3, 4, 5, 9]);
    let addr = roomy.as_ptr() as usize;
    let bytes = block(roomy).x_into_protein_between(0);
    assert_eq!(bytes, vec![0, 3, 4, 5, 0]);
    assert_eq!(
        (bytes.as_ptr() as usize, bytes.capacity()),
        (addr, 5),
        "in place"
    );
}

/// The preliminary stage's read of a block (`SeqDb::x_read_nucleotide_stage_block`) of a
/// damaged database (offsets that are not `start < amb <= next`: the irregular path) and of an
/// empty sequence file is the whole read (`read_nucleotide_search_block`), the same sequences
/// and errors, none deferred, into a worker's buffer too.
#[test]
fn the_stage_reads_irregular_and_empty_blocks_whole() {
    use crate::seqdb::{BlockRange, SearchPath, SeqDb};
    use crate::utils::test_dir::TempDir;

    let dir = TempDir::unique("stage-irregular-unit");
    let root: &std::path::Path = &dir;
    let path = SearchPath::new(root, None, None);
    for (name, nsq) in [("nirr", &[0u8; 8][..]), ("nempty", &[][..])] {
        write_v4_index(
            &root.join(format!("{name}.nin")),
            SeqType::Nucleotide,
            16,
            4,
            &[0, 2, 4, 6, 8],
            Some(&[2, 2, 8, 8, 8]),
        );
        std::fs::write(root.join(format!("{name}.nsq")), nsq).unwrap();
        std::fs::write(root.join(format!("{name}.nhr")), b"").unwrap();
        for stop in [false, true] {
            let mut db =
                SeqDb::open_search_in(name.as_bytes(), SeqType::Nucleotide, &path).unwrap();
            db.set_mt_stop_at_negative(stop);
            for (first, end) in [(0, 4), (1, 3), (2, 4)] {
                let range = BlockRange {
                    volume: 0,
                    first,
                    end,
                    first_ordinal: first,
                };
                let whole = db.read_nucleotide_search_block(range);
                let mut kept = Vec::new();
                for kept in [None, Some(&mut kept)] {
                    let stage =
                        db.x_read_nucleotide_stage_block(range, Some((1_250_001, || true)), kept);
                    match (&whole, stage) {
                        (Ok(whole), Ok(stage)) => {
                            assert_eq!(stage.len(), whole.len(), "{name} {first}..{end}");
                            assert_eq!(stage.stopped_at_negative(), whole.stopped_at_negative());
                            assert!(stage.deferred().is_none());
                            for i in 0..whole.len() {
                                assert_eq!(
                                    format!("{:?}", stage.nucleotide_packed_len(i)),
                                    format!("{:?}", whole.nucleotide_packed_len(i)),
                                    "{name} {first}..{end} {i}"
                                );
                            }
                        }
                        (Err(whole), Err(stage)) => {
                            assert_eq!(stage.to_string(), whole.to_string())
                        }
                        (whole, stage) => panic!("{name} {first}..{end}: {whole:?} {stage:?}"),
                    }
                }
            }
        }
    }
}

/// The pieces of a decode from the file (`x_packed_pieces`) on random ranges: disjoint, ascending
/// and of at most `piece` bytes, they hold every byte of the ranges, start and end at a byte that
/// a range needs, come with the ranges that have bases in them, and are at most one more than the
/// pieces of the whole.
#[test]
fn packed_pieces_cover_the_ranges_once() {
    let mut rng = Random::xorshift(0x5EED_0F3A_11CE_0B0B);
    for case in 0..2000 {
        let piece = 1 + rng.below(40) as usize;
        let length = 1 + rng.below(2000) as usize;
        let mut ranges = Vec::new();
        let mut at = rng.below(300) as usize;
        while at < length {
            let to = (at + 1 + rng.below(if case % 2 == 0 { 9 } else { 400 }) as usize).min(length);
            ranges.push((at, to));
            at = to + rng.below(if case % 3 == 0 { 3 } else { 500 }) as usize;
        }
        let stored = length / 4 + 1;
        let mut needed = vec![false; stored];
        for &(from, to) in &ranges {
            needed[from / 4..to.div_ceil(4)].fill(true);
        }
        let mut last = 0;
        let mut count = 0;
        for (from, to, held) in super::x_packed_pieces(&ranges, piece) {
            let what = format!("case {case}: {from}..{to} of {ranges:?}, piece {piece}");
            assert!(last <= from && from < to && to <= stored, "{what}");
            assert!(to - from <= piece, "{what}");
            assert!(needed[from] && needed[to - 1], "{what}");
            assert!(!needed[last..from].contains(&true), "{what}");
            let mut inside = ranges.clone();
            inside.retain(|range| range.0 < to * 4 && range.1 > from * 4);
            assert_eq!(held, inside, "{what}");
            last = to;
            count += 1;
        }
        assert!(!needed[last..].contains(&true), "case {case}: {ranges:?}");
        assert!(count <= stored / piece + 1, "case {case}: {count} pieces");
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1540-1592
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1707
/// A nucleotide whose packed bytes stay in the file (`XListedLetters`) decodes to the letters of
/// the one read whole and of the decode base by base, whole and in ranges: lengths of the four
/// remainders below, at and above whole pieces, ranges one base around the pieces' edges and
/// random ones, ambiguity runs across both. The least length that leaves the bytes in the file is
/// that of the whole stored bytes.
#[test]
fn letters_decoded_from_the_file_are_those_of_the_sequence_read_whole() {
    use crate::seqdb::{SearchPath, SeqDb};
    use crate::utils::test_dir::TempDir;

    const EDGE: usize = 4 * super::X_PIECE;
    let mut rng = Random::xorshift(0x00F3_2411_0BAD_CAFE);
    let lengths = [
        1,
        4,
        7,
        EDGE - 1,
        EDGE,
        EDGE + 1,
        2 * EDGE + 2,
        2 * EDGE + 70_003,
    ];
    let mut nsq = vec![0u8];
    let (mut starts, mut ambs) = (Vec::new(), Vec::new());
    for &length in &lengths {
        starts.push(nsq.len() as u32);
        nsq.extend((0..length / 4).map(|_| rng.below(256) as u8));
        nsq.push((rng.below(64) as u8) << 2 | (length % 4) as u8);
        ambs.push(nsq.len() as u32);
        let mut offsets: Vec<usize> = (0..40).map(|_| rng.below(length as u64) as usize).collect();
        offsets.extend([EDGE - 2, 2 * EDGE - 3].iter().filter(|&&at| at < length));
        offsets.sort_unstable();
        nsq.extend((0x8000_0000 | (2 * offsets.len() as u32)).to_be_bytes());
        for at in offsets {
            let run = (1 + rng.below(6) as usize).min(length - at) as u32;
            let entry = new_entry(1 + rng.below(15) as u32, run, at as i32);
            nsq.extend(entry.iter().flat_map(|word| word.to_be_bytes()));
        }
    }
    starts.push(nsq.len() as u32);
    let dir = TempDir::unique("listed-letters-unit");
    let root: &std::path::Path = &dir;
    write_v4_index(
        &root.join("ll.nin"),
        SeqType::Nucleotide,
        lengths.iter().sum::<usize>() as u64,
        *lengths.iter().max().unwrap() as u32,
        &starts,
        Some(&ambs),
    );
    std::fs::write(root.join("ll.nsq"), &nsq).unwrap();
    std::fs::write(root.join("ll.nhr"), b"").unwrap();
    let path = SearchPath::new(root, None, None);
    let db = SeqDb::open_search_in(b"ll", SeqType::Nucleotide, &path).unwrap();
    for (ordinal, &length) in (0u32..).zip(&lengths) {
        let whole_bases = (length / 4 * 4) as u64;
        let whole = db.x_read_listed_letters(ordinal, Some((whole_bases + 1, || true)), true);
        let whole = whole.unwrap();
        assert!(!whole.x_in_file(), "{length}");
        let listed = db.x_read_listed_letters(ordinal, Some((whole_bases, || true)), true);
        let listed = listed.unwrap();
        assert!(listed.x_in_file(), "{length}");
        let stored = listed.block().nucleotide_stored(0).unwrap();
        assert_eq!(stored, whole.block().nucleotide_stored(0).unwrap());
        assert_eq!(stored.0, length);
        let runs = stored.1;
        let packed = whole.block().nucleotide_packed(0);
        let by_base = blastna_by_base(packed, length, |seq| whole_runs(&runs, seq));
        for mapped in [false, true] {
            let letters = listed.x_blastna_whole(mapped, length, &runs).unwrap();
            assert!(letters[1..=length] == by_base[..], "{length} whole");
            assert!(letters == whole.x_blastna_whole(mapped, length, &runs).unwrap());
        }
        for case in 0..60 {
            let mut ranges = Vec::new();
            if case < 9 {
                // Two ranges that meet, or leave a base out, one base around a piece's edge.
                let (to, from) = (EDGE - 1 + case % 3, EDGE - 1 + case / 3);
                ranges = vec![(3, to), (from.max(to), length.max(from.max(to) + 1))];
            } else {
                let mut at = rng.below(length as u64) as usize;
                while at < length {
                    let longest = if case % 2 == 0 { 50 } else { 300_000 };
                    let to = (at + 1 + rng.below(longest) as usize).min(length);
                    ranges.push((at, to));
                    at = to + rng.below(length as u64) as usize / 4;
                }
            }
            // The whole length held, and pieces of the ranges with their fences and some more bases.
            let more = rng.below(20_000) as usize;
            let parts = ranges
                .iter()
                .map(|&(from, to)| (from.saturating_sub(1 + more), to + 1 + more));
            let pieces = super::BasePieces::new(parts.collect(), length);
            let all = super::BasePieces::whole(length);
            for slices in [true, false] {
                for runs in [None, Some(&runs[..])] {
                    let read = |stored: &super::XListedLetters<'_>, pieces: &super::BasePieces| {
                        stored
                            .x_blastna_ranges(&ranges, pieces, slices, runs)
                            .unwrap()
                    };
                    let letters = read(&listed, &all);
                    assert!(letters == read(&whole, &all), "{length}: {ranges:?}");
                    for (from, to) in ranges.iter().map(|r| (r.0.min(length), r.1.min(length))) {
                        assert!(letters[from..to] == by_base[from..to], "{length}");
                    }
                    // The pieces hold the same bytes, one piece after another.
                    let in_pieces = read(&listed, &pieces);
                    assert!(in_pieces == read(&whole, &pieces), "{length}: {ranges:?}");
                    let held: Vec<u8> = (0..length)
                        .filter(|&at| pieces.piece_with(at, at + 1).is_some())
                        .map(|at| letters[at])
                        .collect();
                    assert!(in_pieces == held, "{length}: {ranges:?}, {more}");
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1841,2350-2385
/// The damaged forms that a nucleotide's read meets give the same letters, runs and errors with
/// its packed bytes in the file as read whole: runs whose offsets decrease, ambiguity data shorter
/// than their count, a sequence of no base, an ambiguity offset past the sequence's end, and
/// offsets past the end of the file.
#[test]
fn a_damaged_nucleotide_in_the_file_fails_as_one_read_whole() {
    use crate::seqdb::{SearchPath, SeqDb, SeqDbError};
    use crate::utils::test_dir::TempDir;

    let data = |count: u32, offsets: &[i32]| -> Vec<u8> {
        let entries = offsets.iter().flat_map(|&at| new_entry(15, 3, at));
        std::iter::once(0x8000_0000 | count)
            .chain(entries)
            .flat_map(u32::to_be_bytes)
            .collect()
    };
    let packed = [0x1Bu8, 0xE4, 0x1B, 0xE4, 0x02];
    let long = [0x1Bu8; 5001];
    let forms: [(&str, &[u8], Vec<u8>, u32); 5] = [
        ("descend", &packed, data(4, &[12, 2]), 0),
        ("short", &packed, data(6, &[2, 9]), 0),
        ("no base", &[0x00], Vec::new(), 0),
        ("amb > next", &packed, Vec::new(), 1),
        ("intact", &long, data(2, &[5]), 0),
    ];
    let mut nsq = vec![0u8];
    let (mut starts, mut ambs) = (Vec::new(), Vec::new());
    for (_, packed, data, past) in &forms {
        starts.push(nsq.len() as u32);
        nsq.extend(*packed);
        ambs.push(nsq.len() as u32 + past);
        nsq.extend(data);
    }
    starts.push(nsq.len() as u32);
    let dir = TempDir::unique("listed-damaged-unit");
    let root: &std::path::Path = &dir;
    write_v4_index(
        &root.join("ld.nin"),
        SeqType::Nucleotide,
        20_057,
        20_003,
        &starts,
        Some(&ambs),
    );
    std::fs::write(root.join("ld.nhr"), b"").unwrap();
    let path = SearchPath::new(root, None, None);
    // A file one byte short reads as 0 there, to the end of its page; one cut at a page does not.
    for file in [&nsq[..], &nsq[..nsq.len() - 1], &nsq[..4096]] {
        std::fs::write(root.join("ld.nsq"), file).unwrap();
        let db = SeqDb::open_search_in(b"ld", SeqType::Nucleotide, &path).unwrap();
        for (ordinal, (name, ..)) in (0u32..).zip(&forms) {
            let read = |min_bases: Option<u64>| -> Result<_, String> {
                let text = |error: SeqDbError| error.to_string();
                let stored = db
                    .x_read_listed_letters(
                        ordinal,
                        min_bases.map(|min| (min, (|| true) as fn() -> bool)),
                        false,
                    )
                    .map_err(text)?;
                let read = stored.block().nucleotide_stored_reach(0).map_err(text)?;
                let (length, runs, _) = &read;
                let pieces = super::BasePieces::whole(*length);
                let slices = [(1, 6), (7, *length)].map(|range| {
                    stored
                        .x_blastna_ranges(&[range], &pieces, true, None)
                        .map_err(text)
                });
                let whole = stored.x_blastna_whole(false, *length, runs).map_err(text)?;
                Ok((slices, whole, read))
            };
            let listed = read(Some(0));
            assert_eq!(listed, read(None), "{name}, {} bytes", file.len());
            let fails = matches!(*name, "no base" | "amb > next")
                || (*name == "intact" && file.len() == 4096);
            assert_eq!(listed.is_err(), fails, "{name}: {listed:?}");
            if *name == "short" {
                let (slices, _, (_, _, reach)) = listed.unwrap();
                assert!(reach.is_some() && slices[0].is_ok() && slices[1].is_err());
            }
        }
    }
}

/// `BasePieces::around` against a map of the bases: the pieces are the runs of the blocks of 128
/// bases in which a span with the pad on both sides has a base, in order, one after another in the
/// buffer, and each such span is in one piece. The order of the spans changes nothing. `at_places`
/// gives the pieces with a letter at the places asked for.
#[test]
fn pieces_around_spans_are_the_blocks_that_the_spans_touch() {
    let mut rng = Random::xorshift(0x0BA5_E91E_CE50_0002);
    for (count, length, longest) in [
        (0, 500, 90),
        (1, 1, 1),
        (1, 500, 90),
        (40, 20_000, 90),
        (40, 8_192 * 5, 90),
        (30, 1_000_000, 60_000),
        (3_000, 300_000, 90),
        (9_000, 9_000_000, 90),
    ] {
        for pad in [0, 16, 300] {
            let mut spans: Vec<(usize, usize)> = (0..count)
                .map(|_| {
                    let from = rng.below(length as u64) as usize;
                    let to = from + 1 + rng.below(longest) as usize;
                    (from, to.min(length))
                })
                .collect();
            let pieces = super::BasePieces::around(spans.iter().copied(), pad, length);
            let mut held = vec![false; length];
            for &(from, to) in &spans {
                let (from, to) = (from.saturating_sub(pad), (to + pad).min(length));
                held[from / 128 * 128..to.next_multiple_of(128).min(length)].fill(true);
                assert!(
                    pieces.piece_with(from, to).is_some(),
                    "{count}: {from}..{to}"
                );
            }
            let mut want: Vec<(usize, usize, usize)> = Vec::new();
            let (mut base, mut place) = (0, 0);
            for run in held.chunk_by(|one, two| one == two) {
                if run[0] {
                    want.push((base, base + run.len(), place));
                    place += run.len();
                }
                base += run.len();
            }
            assert_eq!(pieces.pieces, want, "{count} spans, pad {pad}");
            assert_eq!(pieces.bases(), place);
            for _ in 0..20 {
                let from = rng.below(place as u64 + 1) as usize;
                let to = from + rng.below(5_000) as usize;
                let there = want.iter().copied();
                let there =
                    there.filter(|piece| piece.2 < to && from < piece.2 + piece.1 - piece.0);
                assert!(pieces.at_places(from, to).eq(there), "{from}..{to}");
            }
            spans.sort_unstable_by_key(|span| std::cmp::Reverse(span.1));
            assert_eq!(super::BasePieces::around(spans, pad, length), pieces);
        }
    }
}

/// `BasePieces` against a map of the bases its parts hold: random parts in any order, some empty,
/// touching, inside another or past the end. The pieces are the runs of held bases, in order; a
/// base's place is the number of held bases before it; `around` gives the whole piece that holds
/// `[from, to)` and its first base, and nothing where a base between them is not held; an empty
/// range is held where the base before it or after it is.
#[test]
fn pieces_hold_the_bases_of_their_parts() {
    let mut rng = Random::xorshift(0x0BA5_E91E_CE50_0001);
    for case in 0..400 {
        let length = 1 + rng.below(120) as usize;
        let parts: Vec<(usize, usize)> = (0..rng.below(7))
            .map(|_| {
                let from = rng.below(length as u64 + 10) as usize;
                (from, from + rng.below(30) as usize)
            })
            .collect();
        let mut held = vec![false; length];
        for &(from, to) in &parts {
            held[from.min(length)..to.min(length)].fill(true);
        }
        let pieces = super::BasePieces::new(parts.clone(), length);
        let bases: Vec<usize> = (0..length).filter(|&at| held[at]).collect();
        assert_eq!(pieces.bases(), bases.len(), "case {case}: {parts:?}");
        for (place, &at) in bases.iter().enumerate() {
            assert_eq!(
                pieces.place(at),
                place,
                "case {case}: base {at} of {parts:?}"
            );
        }
        // Each base's own number as its letter (`length` is below 256).
        let buffer: Vec<u8> = bases.iter().map(|&at| at as u8).collect();
        let around = |from: usize, to: usize| {
            let piece = pieces.piece_with(from, to)?;
            assert!(pieces.covers(piece, from, to), "case {case}: {from}..{to}");
            Some(pieces.letters(&buffer, piece))
        };
        // The empty range at the sequence's end.
        let last = around(length, length);
        assert_eq!(last.is_some(), held[length - 1], "case {case}: {parts:?}");
        assert!(last.is_none_or(|(piece, first)| first + piece.len() == length));
        for from in 0..length {
            for to in from..=length {
                let got = around(from, to);
                let at_a_piece = held[from] || (from > 0 && held[from - 1]);
                if held[from..to].contains(&false) || !at_a_piece {
                    assert_eq!(got, None, "case {case}: {from}..{to} of {parts:?}");
                    continue;
                }
                let first = held[..from]
                    .iter()
                    .rposition(|&base| !base)
                    .map_or(0, |at| at + 1);
                let after = held[to..].iter().position(|&base| !base);
                let end = after.map_or(length, |at| to + at);
                let want: Vec<u8> = (first..end).map(|at| at as u8).collect();
                assert_eq!(got, Some((&want[..], first)), "case {case}: {from}..{to}");
            }
        }
    }
}
