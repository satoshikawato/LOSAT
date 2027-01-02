use super::*;
use crate::algorithm::tblastx::blast_aascan::{s_blast_aa_scan_subject, XNoBase};
use crate::algorithm::tblastx::lookup::build_ncbi_lookup;
use crate::algorithm::tblastx::translation::{generate_frames, QueryFrame};
use crate::algorithm::tblastx::x_aascan_bf::x_scan_one_range_bf_by;
use crate::config::ScoringMatrix;
use crate::stats::lookup_protein_params_ungapped;
use crate::utils::genetic_code::GeneticCode;
use crate::utils::random_tests::Random;

/// The frames of a query, as the search holds them.
fn query_frames(dna: &[u8], code: &GeneticCode) -> Vec<QueryFrame> {
    generate_frames(dna, code)
        .into_iter()
        .map(QueryFrame::from)
        .collect()
}

/// One scan call: (pairs, array_size, s_range) -> hits.
type ScanCall<'a> = dyn FnMut(&mut [BlastOffsetPair], i32, &mut [i32; 3]) -> i32 + 'a;

/// The scans of a compacted table: LOSAT_X_TBXCELLCOPY on and off, in the form for this CPU and with
/// the portable bit count.
type CompactScan = fn(
    &BlastAaLookupTable,
    &[u32],
    &[u8],
    &[(i32, i32)],
    &mut [BlastOffsetPair],
    i32,
    &mut [i32; 3],
    u32,
) -> i32;
const COMPACT_SCANS: [(&str, CompactScan); 4] = [
    ("copy", x_scan_subject_compact_by::<true>),
    ("no copy", x_scan_subject_compact_by::<false>),
    ("copy, portable", x_scan_subject_compact_in::<true>),
    ("no copy, portable", x_scan_subject_compact_in::<false>),
];

/// The branch-free scan of a table of the full backbone.
type FullScan = fn(
    &BlastAaLookupTable,
    &[u8],
    &[(i32, i32)],
    &mut [BlastOffsetPair],
    i32,
    &mut [i32; 3],
) -> i32;
/// The branch-free scans of a table of the full backbone: LOSAT_X_TBXCELLCOPY on and off.
const FULL_SCANS: [(&str, FullScan); 2] = [
    ("full, copy", full_scan::<true>),
    ("full, no copy", full_scan::<false>),
];

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
/// `x_scan_subject_bf` with the copy of LOSAT_X_TBXCELLCOPY on or off (`COPY`).
fn full_scan<const COPY: bool>(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    let word_length = lookup.word_length;
    let mut totalhits = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        totalhits += x_scan_one_range_bf_by::<COPY, XNoBase>(
            lookup,
            subject,
            &mut offset_pairs[totalhits as usize..],
            array_size - totalhits,
            s_range,
            XNoBase,
        );
        if s_range[1] <= s_last {
            break;
        }
    }
    totalhits
}

// The calls of the reference loop (aa_ungapped.c:500-516) for one subject: (offset pairs,
// s_range) after each call of `scan` (pairs, array_size, s_range -> hits).
fn calls(
    word_length: i32,
    seq_ranges: &[(i32, i32)],
    array_size: usize,
    scan: &mut ScanCall<'_>,
) -> Vec<(Vec<(u32, u32)>, [i32; 3])> {
    let slack = X_SCAN_BF_SLACK.max(crate::algorithm::tblastx::x_scan_byte::X_SCAN_BYTE_SLACK);
    let mut pairs = vec![BlastOffsetPair::default(); array_size + slack];
    let mut scan_range = [0, seq_ranges[0].0, seq_ranges[0].1 - word_length];
    let mut out = Vec::new();
    while scan_range[1] <= scan_range[2] {
        let hits = scan(&mut pairs, array_size as i32, &mut scan_range);
        let got = pairs[..hits as usize]
            .iter()
            .map(|pair| (pair.q_off, pair.s_off))
            .collect();
        out.push((got, scan_range));
        assert!(out.len() < 1_000_000, "scan does not advance");
    }
    out
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131 (the function compared
// against, as `s_blast_aa_scan_subject`). Not a port of an NCBI unit case: the pairs and the
// `s_range` of every call must equal the reference's, for TBLASTX tables (the six frames of
// nucleotide queries), subjects of one or several ranges (as masked subjects have, ranges of
// fewer letters than a word among them) and offset arrays that stop the scan after a few words
// (as aascan_unit_test.cpp's ScanOffsetTest scans).
#[test]
fn x_scan_subject_bf_and_compact_equal_ncbi_scan_on_random_subjects() {
    let mut rng = Random::xorshift(0x2545_f491_4f6c_dd1d);
    let code = GeneticCode::from_id(1);
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let mut compared = 0usize;
    let mut stops = 0usize;
    let mut range_stops = 0usize;
    for case in 0..24 {
        let num_queries = [1, 1, 2, 6][case % 4];
        let queries: Vec<_> = (0..num_queries)
            .map(|_| {
                let len = 30 + rng.below(1_200);
                let dna: Vec<u8> = (0..len).map(|_| b"ACGT"[rng.below(4)]).collect();
                query_frames(&dna, &code)
            })
            .collect();
        let threshold = [13, 11, 15][case % 3];
        let (lookup, _) = build_ncbi_lookup(&queries, threshold, &karlin, true);
        let (mut compact, _) = build_ncbi_lookup(&queries, threshold, &karlin, true);
        let rank = x_compact(&mut compact);
        assert!(compact.backbone.len() < lookup.backbone.len());
        // LOSAT_X_TBXSCANBYTE: the scan on presence bytes, on any table that `fits`, in the forms
        // `x_tbx_scan_byte` asks for: on aarch64 the plain loops for the full backbone
        // (`x_scan_byte_tests.rs` runs the vector forms there).
        let on = x_tbx_scan_byte(true).on();
        let presence = on.then(|| x_tbx_presence(&lookup, false));
        let compact_presence = on.then(|| x_tbx_presence(&compact, true));
        let longest = lookup.longest_chain.max(1) as usize;
        // A translated frame in ncbistdaa: residues 1..=25 (X = 21, stop = 25 included),
        // sentinel 0 after the last one.
        let len = [3, 4, 255, 256, 257, 1_000, 20_000][case % 7];
        let mut subject: Vec<u8> = (0..len).map(|_| 1 + rng.below(25) as u8).collect();
        subject.push(0);
        // One range; three ranges, the middle one shorter than a word; ranges every ~300
        // letters with gaps between them.
        let mut cuts = vec![(0, len)];
        let mut three = vec![(0, len / 3), (len / 2, len / 2 + 2), (2 * len / 3, len)];
        three.retain(|&(l, r)| l < r);
        let mut many = Vec::new();
        let mut left = rng.below(20_i32);
        while left < len {
            let right = (left + 1 + rng.below(600_i32)).min(len);
            many.push((left, right));
            left = right + rng.below(40_i32);
        }
        for ranges in [&mut cuts, &mut three, &mut many] {
            if ranges.is_empty() {
                continue;
            }
            for array_size in [
                longest,
                longest + 1,
                longest + 2,
                3 * longest,
                4096 + longest,
            ] {
                let wl = lookup.word_length;
                let want = calls(wl, ranges, array_size, &mut |p, a, r| {
                    s_blast_aa_scan_subject(&lookup, &subject, ranges, p, a, r)
                });
                let got = calls(wl, ranges, array_size, &mut |p, a, r| {
                    x_scan_subject_bf(&lookup, &subject, ranges, p, a, r, XNoBase)
                });
                assert_eq!(
                    got, want,
                    "case {case} ranges {ranges:?} array_size {array_size}"
                );
                if let Some(presence) = &presence {
                    let byte_got = calls(wl, ranges, array_size, &mut |p, a, r| {
                        x_scan_subject_byte(&lookup, &[], presence, &subject, ranges, p, a, r, 0)
                    });
                    assert_eq!(
                        byte_got, want,
                        "byte: case {case} ranges {ranges:?} array_size {array_size}"
                    );
                }
                if let Some(presence) = &compact_presence {
                    let byte_got = calls(wl, ranges, array_size, &mut |p, a, r| {
                        x_scan_subject_byte(&compact, &rank, presence, &subject, ranges, p, a, r, 0)
                    });
                    assert_eq!(
                        byte_got, want,
                        "compact, byte: case {case} ranges {ranges:?} array_size {array_size}"
                    );
                }
                // The compacted table (`x_compact`).
                for (form, scan) in COMPACT_SCANS {
                    let got = calls(wl, ranges, array_size, &mut |p, a, r| {
                        scan(&compact, &rank, &subject, ranges, p, a, r, 0)
                    });
                    assert_eq!(
                        got, want,
                        "{form}: case {case} ranges {ranges:?} array_size {array_size}"
                    );
                }
                // Every form with a base: the pairs of the scan without one, each subject offset plus
                // the base, and the same `s_range` after every call.
                for base in [1u32, (1 << 29) - 1 - len as u32, rng.below(1 << 28) as u32] {
                    let moved: Vec<_> = want
                        .iter()
                        .map(|(pairs, r)| {
                            let pairs = pairs.iter().map(|&(q, s)| (q, s + base)).collect();
                            (pairs, *r)
                        })
                        .collect();
                    let check = |form: &str, scan: &mut ScanCall<'_>| {
                        assert_eq!(
                            calls(wl, ranges, array_size, scan),
                            moved,
                            "{form} base {base}: case {case} ranges {ranges:?} array {array_size}"
                        );
                    };
                    check("reference", &mut |p, a, r| {
                        x_scan_subject(false, &lookup, &subject, ranges, p, a, r, base)
                    });
                    check("branch-free", &mut |p, a, r| {
                        x_scan_subject(true, &lookup, &subject, ranges, p, a, r, base)
                    });
                    if let Some(presence) = &presence {
                        check("byte", &mut |p, a, r| {
                            x_scan_subject_byte(
                                &lookup,
                                &[],
                                presence,
                                &subject,
                                ranges,
                                p,
                                a,
                                r,
                                base,
                            )
                        });
                    }
                    if let Some(presence) = &compact_presence {
                        check("compact, byte", &mut |p, a, r| {
                            x_scan_subject_byte(
                                &compact, &rank, presence, &subject, ranges, p, a, r, base,
                            )
                        });
                    }
                    for (form, scan) in COMPACT_SCANS {
                        check(form, &mut |p, a, r| {
                            scan(&compact, &rank, &subject, ranges, p, a, r, base)
                        });
                    }
                }
                compared += want.iter().map(|(pairs, _)| pairs.len()).sum::<usize>();
                stops += want.len().saturating_sub(1);
                range_stops += want.iter().filter(|(_, r)| r[0] > 0).count();
            }
        }
    }
    // The cases above must reach the capacity stop, later ranges and many hits.
    assert!(compared > 100_000, "{compared} pairs compared");
    assert!(stops > 100, "{stops} capacity stops");
    assert!(
        range_stops > 100,
        "{range_stops} calls ending past the first range"
    );
}

// No NCBI counterpart: the choice of `x_scan_bf_for` (module text). A short query's table has
// its presence bit in fewer than half of the cells; with half of the cells set, NCBI's loop.
#[test]
fn x_table_sparse_counts_the_presence_bits() {
    let mut rng = Random::xorshift(0x0123_4567_89ab_cdef);
    let dna: Vec<u8> = (0..2_000).map(|_| b"ACGT"[rng.below(4)]).collect();
    let code = GeneticCode::from_id(1);
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let (mut lookup, _) = build_ncbi_lookup(&[query_frames(&dna, &code)], 13, &karlin, true);
    assert!(x_table_sparse(&lookup));
    let cells = lookup.backbone.len();
    lookup.pv.fill(0);
    for index in 0..cells / 2 {
        lookup.pv[index >> 5] |= 1 << (index & 31);
    }
    assert!(!x_table_sparse(&lookup), "half of {cells} cells set");
    lookup.pv[(cells / 2 - 1) >> 5] &= !(1 << ((cells / 2 - 1) & 31));
    assert!(
        x_table_sparse(&lookup),
        "one cell fewer than half of {cells}"
    );
}

// No NCBI counterpart: the compact scan checks its range as the reference scan does
// (`assert_scan_range_bounds`), where it read past the subject before.
#[test]
#[should_panic(expected = "subject scan range exceeds subject slice")]
fn x_scan_compact_stops_on_a_range_past_the_subject() {
    let code = GeneticCode::from_id(1);
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let queries = vec![query_frames(b"ATGAAAACCGCGTATATTGCGAAACAGCGCCAGATT", &code)];
    let (mut compact, _) = build_ncbi_lookup(&queries, 13, &karlin, true);
    let rank = x_compact(&mut compact);
    let subject = [1u8; 10];
    // A range of 12 letters on a subject of 10: its last word (at 9) ends past the subject.
    let seq_ranges = [(0, 12)];
    let mut pairs = vec![BlastOffsetPair::default(); 8 + X_SCAN_BF_SLACK];
    let mut range = [0, 0, 12 - 3];
    x_scan_subject_compact_in::<true>(
        &compact,
        &rank,
        &subject,
        &seq_ranges,
        &mut pairs,
        8,
        &mut range,
        0,
    );
}

/// A table of `word`-letter words (the full backbone, a cell for every index the mask lets
/// through) with `size` hits in the cell of every `(index, size)`, ascending; the hits are numbered
/// from 1 on, and the overflow array ends with the last run.
fn table_of(word: usize, cells_of: &[(usize, usize)]) -> BlastAaLookupTable {
    let code = GeneticCode::from_id(1);
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let queries = vec![query_frames(b"ATGAAAACCGCGTATATTGCGAAACAGCGCCAGATT", &code)];
    let (mut lookup, _) = build_ncbi_lookup(&queries, 13, &karlin, true);
    let cells = 1usize << (5 * word);
    let mut backbone = vec![BackboneCell::default(); cells];
    let mut pv = vec![0u32; cells >> PV_ARRAY_BTS];
    let mut overflow: Vec<i32> = Vec::new();
    let mut next = 1i32;
    let mut longest = 0usize;
    for &(index, size) in cells_of {
        let hits = next..next + size as i32;
        next = hits.end;
        longest = longest.max(size);
        pv[index >> PV_ARRAY_BTS] |= 1 << (index & PV_ARRAY_MASK);
        let cell = &mut backbone[index];
        cell.num_used = size as i32;
        if size <= AA_HITS_PER_CELL {
            for (entry, hit) in cell.entries.iter_mut().zip(hits) {
                *entry = hit;
            }
        } else {
            cell.set_cursor(overflow.len());
            overflow.extend(hits);
        }
    }
    lookup.backbone = backbone.into();
    lookup.pv = pv;
    lookup.overflow = overflow.into();
    lookup.word_length = word as i32;
    lookup.mask = (cells - 1) as i32;
    lookup.longest_chain = longest as i32;
    lookup
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131 (the function compared
// against, as `s_blast_aa_scan_subject`). Every call of the scans of a compacted table, and of the
// branch-free scan of the full one, returns the reference's pairs and
// `s_range`, on made tables of words of 1 to 4 letters (words of one letter take the general word
// loop, `x_candidates`): cells of 1 to 3, 4 to 8 and more hits, the last cell of the table (the
// word of letters 31) with its hits in the cell or in the last run of the overflow array; ranges of
// one word, a block and a word more or less, and several; arrays that the longest chain fills, so
// that calls stop for room and resume. So does the scan on presence bytes of the compacted tables of
// 3 letters (LOSAT_X_TBXSCANBYTE). No entry past `array_size` plus the scan's slack is written.
#[test]
fn x_scan_compact_equals_ncbi_scan_on_made_tables() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    const GUARD: BlastOffsetPair = BlastOffsetPair {
        q_off: u32::MAX,
        s_off: u32::MAX,
    };
    let (mut pairs_seen, mut stops) = (0usize, 0usize);
    let mut sizes_seen = [false; 31];
    // (word size, kept cells, hits of the last cell).
    for (word, kept, last) in [
        (1usize, 12usize, 5usize),
        (2, 300, 1),
        (2, 300, 4),
        (3, 4_000, 2),
        (3, 4_000, 3),
        (3, 4_000, 4),
        (3, 4_000, 5),
        (3, 4_000, 7),
        (3, 4_000, 8),
        (3, 4_000, 9),
        (3, 4_000, 11),
        (3, 4_000, 12),
        (3, 4_000, 30),
        (4, 20_000, 3),
        (4, 20_000, 9),
    ] {
        let cells = 1usize << (5 * word);
        let mut indexes: Vec<usize> = (0..2 * kept).map(|_| rng.below(cells - 1)).collect();
        indexes.sort_unstable();
        indexes.dedup();
        // Every second one or so; the last cell is the table's.
        let drop = indexes.len().saturating_sub(kept - 1);
        for _ in 0..drop {
            let at = rng.below(indexes.len());
            indexes.swap_remove(at);
        }
        indexes.sort_unstable();
        indexes.push(cells - 1);
        let kept = indexes.len();
        let cells_of: Vec<(usize, usize)> = indexes
            .iter()
            .enumerate()
            .map(|(k, &index)| {
                let size = match (k + 1 == kept, rng.below(4)) {
                    (true, _) => last,
                    (_, 0 | 1) => 1 + rng.below(3),
                    (_, 2) => 4 + rng.below(5),
                    _ => 9 + rng.below(22),
                };
                (index, size)
            })
            .collect();
        let lookup = table_of(word, &cells_of);
        let mut compact = table_of(word, &cells_of);
        let rank = x_compact(&mut compact);
        assert_eq!(compact.backbone.len(), kept);
        let presence =
            (word == 3 && x_tbx_scan_byte(true).on()).then(|| x_tbx_presence(&compact, true));
        let longest = lookup.longest_chain as usize;
        for len in [word, 255 + word - 1, 256 + word - 1, 257 + word - 1, 1_500] {
            // Words with a cell, the last cell's among them, and letters at random: codes up to 31,
            // and any byte, whose high bits reach the letters before it in NCBI's index.
            let mut subject: Vec<u8> = Vec::new();
            while subject.len() < len {
                match rng.below(5) {
                    0 => subject.push(rng.below(32) as u8),
                    1 => subject.extend(vec![31u8; word]),
                    2 => subject.push(rng.below(256) as u8),
                    _ => {
                        let index = indexes[rng.below(kept)];
                        subject.extend((0..word).rev().map(|j| ((index >> (5 * j)) & 31) as u8));
                    }
                }
            }
            subject.truncate(len);
            // The subject's last word is the last cell's.
            subject[len - word..].fill(31);
            subject.push(0);
            let len = len as i32;
            let wl = word as i32;
            let several = [(0, wl), (wl + 1, len / 2), (len / 2, len)];
            let whole = [(0, len)];
            let ranges_of: &[&[(i32, i32)]] = if len >= 200 {
                &[&whole, &several]
            } else {
                &[&whole]
            };
            for &ranges in ranges_of {
                for array_size in [longest, longest + 1, longest + 3, 7 * longest, 40_000] {
                    let want = calls(wl, ranges, array_size, &mut |p, a, r| {
                        s_blast_aa_scan_subject(&lookup, &subject, ranges, p, a, r)
                    });
                    pairs_seen += want.iter().map(|(pairs, _)| pairs.len()).sum::<usize>();
                    stops += want.len() - 1;
                    let mut forms: Vec<(&str, usize, Box<ScanCall<'_>>)> = Vec::new();
                    for (form, scan) in FULL_SCANS {
                        let (lookup, subject) = (&lookup, &subject);
                        forms.push((
                            form,
                            X_SCAN_BF_SLACK,
                            Box::new(move |p, a, r| scan(lookup, subject, ranges, p, a, r)),
                        ));
                    }
                    for (form, scan) in COMPACT_SCANS {
                        let (compact, rank, subject) = (&compact, &rank, &subject);
                        forms.push((
                            form,
                            X_SCAN_BF_SLACK,
                            Box::new(move |p, a, r| {
                                scan(compact, rank, subject, ranges, p, a, r, 0)
                            }),
                        ));
                    }
                    if let Some(presence) = &presence {
                        let (compact, rank, subject) = (&compact, &rank, &subject);
                        forms.push((
                            "byte",
                            x_scan_byte::X_SCAN_BYTE_SLACK,
                            Box::new(move |p, a, r| {
                                x_scan_subject_byte(
                                    compact, rank, presence, subject, ranges, p, a, r, 0,
                                )
                            }),
                        ));
                    }
                    for (form, slack, mut scan) in forms {
                        let got = calls(wl, ranges, array_size, &mut |p, a, r| {
                            let room = a as usize + slack;
                            p[room..].fill(GUARD);
                            let pairs = &mut p[..room];
                            let hits = scan(pairs, a, r);
                            assert!(p[room..]
                                .iter()
                                .all(|pair| (pair.q_off, pair.s_off) == (u32::MAX, u32::MAX)));
                            hits
                        });
                        assert!(
                            got == want,
                            "word {word} kept {kept} last {last} len {len} array_size {array_size} \
                             ranges {ranges:?} {form}"
                        );
                    }
                }
            }
        }
        for cell in lookup.backbone.iter().filter(|cell| cell.num_used > 0) {
            sizes_seen[cell.num_used as usize] = true;
        }
    }
    assert!(pairs_seen > 100_000, "{pairs_seen} pairs compared");
    assert!(stops > 1_000, "{stops} capacity stops");
    assert!(sizes_seen[1..].iter().all(|&seen| seen), "{sizes_seen:?}");
}

// No NCBI counterpart: a compacted table (`x_compact`) holds the cell of a presence bit at its
// rank, not at the bit's index, so the branch-free scan (`x_aascan_bf.rs` `x_scan_one_range_bf`),
// which reads the cell at the index, refuses one in debug builds before any read; its callers scan
// such a table with `x_scan_one_range_compact`.
#[cfg(debug_assertions)]
#[test]
#[should_panic(expected = "a compacted table")]
fn x_scan_bf_refuses_a_compacted_table_in_debug_builds() {
    let code = GeneticCode::from_id(1);
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let queries = vec![query_frames(b"ATGAAAACCGCGTATATTGCGAAACAGCGCCAGATT", &code)];
    let (mut compact, _) = build_ncbi_lookup(&queries, 13, &karlin, true);
    let full = compact.backbone.len();
    let _rank = x_compact(&mut compact);
    assert!(compact.backbone.len() < full);
    let subject = [1u8; 10];
    let mut pairs = vec![BlastOffsetPair::default(); 8 + X_SCAN_BF_SLACK];
    x_scan_subject_bf(
        &compact,
        &subject,
        &[(0, 10)],
        &mut pairs,
        8,
        &mut [0, 0, 7],
        XNoBase,
    );
}
