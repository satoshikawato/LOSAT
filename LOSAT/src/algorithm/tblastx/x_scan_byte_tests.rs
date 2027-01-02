use super::*;
use crate::algorithm::tblastx::blast_aascan::s_blast_aa_scan_subject_one_range;
use crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile;
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::algorithm::tblastx::x_scan_bf::x_compact;
use crate::config::ScoringMatrix;
use crate::stats::lookup_protein_params_ungapped;
use crate::utils::random_tests::Random;

const AMINO: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

// The frame tblastn's `encode_tblastn_lookup_query(query, None, false)` gives a query of the
// 20 common letters (blastp's `encode_protein_query_frame_with_seg` without SEG), built here
// so that the tests stay below tblastn (the layering of `tests/check_program_edges.py`).
fn protein_frame(query: &[u8]) -> QueryFrame {
    let mut aa_seq = Vec::with_capacity(query.len() + 2);
    aa_seq.push(0);
    aa_seq.extend(
        query
            .iter()
            .map(|&a| crate::utils::matrix::aa_char_to_ncbistdaa(a)),
    );
    aa_seq.push(0);
    QueryFrame {
        frame: 0,
        aa_seq: aa_seq.into(),
        aa_seq_nomask: None,
        aa_len: query.len(),
        orig_len: query.len(),
        seg_masks: Vec::new(),
    }
}

fn lookup_for(queries: &[Vec<u8>], threshold: i32) -> BlastAaLookupTable {
    let frames: Vec<_> = queries
        .iter()
        .map(|query| vec![protein_frame(query)])
        .collect();
    let karlin = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    build_ncbi_lookup_for_profile(
        &frames,
        threshold,
        &karlin,
        false,
        ScoringMatrix::Blosum62,
        3,
    )
    .0
}

/// The scan calls of one range as `x_scan_unit` makes them: (offset pairs, s_range[1]) after
/// each call; `vector` = `None` for NCBI's loop. `RESUMED` counts the calls that resume the
/// block held by the call before: a block is held and was kept for this call's subject and
/// `s_range` (`resume`: one `XScanHeldOf` for the range, as `LOSAT_X_TBNSCANRESUME` keeps it;
/// else a new one per call).
fn calls(
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    range: (i32, i32),
    array_size: usize,
    form: Option<Form>,
) -> Vec<(Vec<(u32, u32)>, i32)> {
    calls_held(lookup, presence, subject, range, array_size, form, false)
}

/// The list entries every form runs with (LOSAT_X_COPYHOLD): `0` = `u16` (the words' positions;
/// the plain loops, and the vector forms with `=0`), `1` = `XOff` (their subject offsets, the
/// vector forms' default, copied by `copy_two`, or by `copy_block_hold` with LOSAT_X_COPYTWO off;
/// with the plain loops the same values, tested too).
const ENTRIES: [u8; 2] = [0, 1];

/// A scan form: `scan`'s `(vector, two, step)`, then the list entry (`ENTRIES`).
type Form = (bool, bool, bool, u8);

/// The forms `(vector, two, step)` with each list entry of `ENTRIES`.
fn with_entries(forms: &[(bool, bool, bool)]) -> Vec<Form> {
    ENTRIES
        .iter()
        .flat_map(|&e| {
            forms
                .iter()
                .map(move |&(vector, two, step)| (vector, two, step, e))
        })
        .collect()
}

thread_local! {
    static RESUMED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// `calls`, with one `XScanHeldOf` for the range when `resume`. `form` = a `Form`; `None` = NCBI's
/// scan.
fn calls_held(
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    range: (i32, i32),
    array_size: usize,
    form: Option<Form>,
    resume: bool,
) -> Vec<(Vec<(u32, u32)>, i32)> {
    let table = XByteTable::new(lookup, presence);
    calls_on(table, subject, range, array_size, form, resume)
}

/// `calls_held` on a checked `table` of either layout (`None` = NCBI's scan: the full backbone).
fn calls_on<L: XLayout>(
    table: XByteTable<'_, L>,
    subject: &[u8],
    range: (i32, i32),
    array_size: usize,
    form: Option<Form>,
    resume: bool,
) -> Vec<(Vec<(u32, u32)>, i32)> {
    let args = (table, subject, range, array_size, form, resume);
    match form {
        Some((_, _, _, 1)) => calls_of::<XOff, L>(args),
        _ => calls_of::<u16, L>(args),
    }
}

/// `calls_on` with the list entry `T` (`XCand`).
#[allow(clippy::type_complexity)]
fn calls_of<T: XCand, L: XLayout>(
    (table, subject, range, array_size, form, resume): (
        XByteTable<'_, L>,
        &[u8],
        (i32, i32),
        usize,
        Option<Form>,
        bool,
    ),
) -> Vec<(Vec<(u32, u32)>, i32)> {
    let mut held = XScanHeldOf::<T, L>::new(table);
    // Guard entries after the slack: no form may write past `array_size + X_SCAN_BYTE_SLACK`.
    let guard = BlastOffsetPair {
        q_off: 0xdead_beef,
        s_off: 0xfeed_f00d,
    };
    let end = array_size + X_SCAN_BYTE_SLACK;
    let mut pairs = vec![BlastOffsetPair::default(); end];
    pairs.resize(end + 2 * X_SCAN_BYTE_SLACK, guard);
    let mut scan_range = [0, range.0, range.1];
    let mut out = Vec::new();
    // The same calls with a base (`XScanBase`), without `resume`.
    let base = (1u32 << 29) - 1 - subject.len() as u32;
    let mut based_pairs = pairs.clone();
    while scan_range[1] <= scan_range[2] {
        let mut based_range = scan_range;
        let hits = match form {
            Some((vector, two, step, _)) => {
                if !resume {
                    held = XScanHeldOf::<T, L>::new(table);
                } else if held.next < held.n && held.at == held_at(subject, &scan_range) {
                    RESUMED.with(|r| r.set(r.get() + 1));
                }
                scan(
                    vector,
                    two,
                    step,
                    subject,
                    &mut pairs,
                    array_size as i32,
                    &mut scan_range,
                    &mut held,
                    XNoBase,
                )
            }
            None => s_blast_aa_scan_subject_one_range(
                table.lookup,
                subject,
                &mut pairs,
                array_size as i32,
                &mut scan_range,
            ),
        };
        let got: Vec<_> = pairs[..hits as usize]
            .iter()
            .map(|pair| (pair.q_off, pair.s_off))
            .collect();
        if let (Some((vector, two, step, _)), false) = (form, resume) {
            let based_hits = scan(
                vector,
                two,
                step,
                subject,
                &mut based_pairs,
                array_size as i32,
                &mut based_range,
                &mut XScanHeldOf::<T, L>::new(table),
                base,
            );
            let less_base: Vec<_> = based_pairs[..based_hits as usize]
                .iter()
                .map(|pair| (pair.q_off, pair.s_off.wrapping_sub(base)))
                .collect();
            assert_eq!((&less_base, based_range), (&got, scan_range), "with a base");
        }
        out.push((got, scan_range[1]));
        assert!(
            pairs[end..]
                .iter()
                .all(|pair| (pair.q_off, pair.s_off) == (guard.q_off, guard.s_off)),
            "write past the slack (array_size {array_size}, form {form:?})"
        );
        assert!(out.len() < 1_000_000, "scan does not advance");
    }
    out
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (the function
// compared against, as `s_blast_aa_scan_subject_one_range`). Not a port of an NCBI unit case:
// the pairs and the `s_range[1]` of every call must equal the reference's, with offset arrays
// that stop the scan after a few words (as aascan_unit_test.cpp's ScanOffsetTest scans), cells
// past `AA_HITS_PER_CELL` hits, every letter value of ncbistdaa, and block ends at every
// alignment. Each form scans the table and its compacted copy (`x_scan_bf.rs` `x_compact`).
#[test]
fn x_scan_byte_equals_ncbi_scan_on_random_subjects() {
    RESUMED.with(|r| r.set(0));
    let mut rng = Random::xorshift(0x2545_f491_4f6c_dd1d);
    // (vector, two, step): the plain loops, the vector forms with `list`, those with the copy in
    // two steps (LOSAT_X_COPYTWO), and the list by masks (LOSAT_X_LISTSTEP, the default) with and
    // without the two steps. Each with every list entry (`ENTRIES`, LOSAT_X_COPYHOLD).
    let forms = with_entries(if vector_detected() {
        &[
            (false, false, false),
            (true, false, false),
            (true, true, false),
            (true, true, true),
            (true, false, true),
        ]
    } else {
        &[(false, false, false)]
    });
    let mut compared = 0usize;
    let mut stops = 0usize;
    let mut big_cells = 0usize;
    // Chains longer than a run, and chains too near the overflow array's end for one.
    let mut past_run = 0usize;
    let mut near_end = 0usize;
    // Cases 24 and on: dense tables (48 queries; many chains and full blocks of candidates), after
    // the others so that their draws stay.
    for case in 0..28 {
        let dense = case >= 24;
        let num_queries = if dense { 48 } else { [1, 1, 3, 12][case % 4] };
        let queries: Vec<Vec<u8>> = (0..num_queries)
            .map(|_| {
                let len = 20 + rng.below(380);
                (0..len).map(|_| AMINO[rng.below(AMINO.len())]).collect()
            })
            .collect();
        let threshold = [11, 13, 15][case % 3];
        let lookup = lookup_for(&queries, threshold);
        assert!(fits(&lookup), "tblastn's table must fit");
        let presence = build_presence(&lookup, false);
        let mut compact = lookup_for(&queries, threshold);
        x_compact(&mut compact);
        let compact_presence = build_presence(&compact, true);
        assert!(compact.backbone.len() < lookup.backbone.len());
        assert_eq!(*compact_presence, *presence, "case {case}");
        let compact = XByteTable::compact(&compact, &compact_presence);
        big_cells += lookup
            .backbone
            .iter()
            .filter(|cell| cell.num_used as usize > AA_HITS_PER_CELL)
            .count();
        for cell in &lookup.backbone {
            if cell.num_used as usize > AA_HITS_PER_CELL {
                past_run += usize::from(cell.num_used as usize > X_CHAIN_RUN);
                near_end += usize::from(cell.cursor() + X_CHAIN_RUN > lookup.overflow.len());
            }
        }
        let longest = lookup.longest_chain.max(1) as usize;
        // A frame in ncbistdaa (0..=27; a translated subject has 1..=25), sentinel 0 after it.
        let len = if dense {
            [256, 257, 1_000, 3_000][case % 4]
        } else {
            [3, 4, 255, 256, 257, 271, 1_000, 20_000][case % 8]
        };
        let mut subject: Vec<u8> = (0..len).map(|_| rng.below(28) as u8).collect();
        subject.push(0);
        let last = len - 3;
        let ranges = [
            (0, last.max(0)),
            (1.min(last.max(0)), last.max(0)),
            (len / 3, last.max(len / 3)),
            (5.min(last.max(0)), (last - 7).max(5.min(last.max(0)))),
        ];
        for &range in &ranges {
            for array_size in [
                longest,
                longest + 1,
                longest + 2,
                3 * longest,
                3 * longest + 1,
                4096 + longest,
                32768 + longest,
                longest * 1024,
            ] {
                let want = calls(&lookup, &presence, &subject, range, array_size, None);
                for &form in &forms {
                    for resume in [false, true] {
                        let got = calls_held(
                            &lookup,
                            &presence,
                            &subject,
                            range,
                            array_size,
                            Some(form),
                            resume,
                        );
                        assert_eq!(
                            got, want,
                            "case {case} range {range:?} array_size {array_size} form {form:?} \
                                 resume {resume}"
                        );
                        let got =
                            calls_on(compact, &subject, range, array_size, Some(form), resume);
                        assert_eq!(
                            got, want,
                            "compacted: case {case} range {range:?} array_size {array_size} form \
                                 {form:?} resume {resume}"
                        );
                    }
                }
                compared += want.iter().map(|(pairs, _)| pairs.len()).sum::<usize>();
                stops += want.len().saturating_sub(1);
            }
        }
    }
    // The cases above must reach the capacity stop (each one resumed in its block with
    // `resume`), many hits and cells of the overflow.
    assert!(compared > 100_000, "{compared} pairs compared");
    assert!(stops > 100, "{stops} capacity stops");
    assert_eq!(
        RESUMED.with(|r| r.get()),
        2 * stops * forms.len(),
        "every stop resumed in its block"
    );
    assert!(big_cells > 0, "no cell past {AA_HITS_PER_CELL} hits");
    assert!(past_run > 0, "no chain past a run of {X_CHAIN_RUN} hits");
    assert!(
        near_end > 0,
        "no chain too near the overflow array's end for a run"
    );
}

// No NCBI counterpart: `x_table_takes` decides from `pv` what the presence bytes say, on sparse and
// dense tables, in every mode; the ones counted from `pv` are the ones of the bytes; and
// `x_table_presence` builds the bytes of the tables taken and of no other.
#[test]
fn table_takes_follows_the_presence_bytes() {
    let mut rng = Random::xorshift(0x2545_f491_4f6c_dd1d);
    let modes = [
        XScanByte::Off,
        XScanByte::On { vector: false },
        XScanByte::On { vector: true },
        XScanByte::Sparse,
    ];
    let mut sides = [0usize; 2];
    for case in 0..24 {
        let queries: Vec<Vec<u8>> = (0..1 + case % 4)
            .map(|_| {
                let len = 8 + rng.below([40, 400, 4_000][case % 3]);
                (0..len).map(|_| AMINO[rng.below(AMINO.len())]).collect()
            })
            .collect();
        let lookup = lookup_for(&queries, [11, 13, 15][case % 3]);
        assert!(fits(&lookup), "a tblastn-shaped table fits");
        let bytes = build_presence(&lookup, false);
        let ones = bytes.iter().filter(|&&b| b == 1).count();
        assert_eq!(presence_ones(&lookup), ones, "case {case}");
        for mode in modes {
            let want = match mode {
                XScanByte::Off => false,
                XScanByte::On { .. } => true,
                XScanByte::Sparse => ones * 10 <= lookup.backbone.len() * X_SPARSE_TENTHS,
            };
            assert_eq!(x_table_takes(mode, &lookup), want, "case {case} {mode:?}");
            let built = x_table_presence(mode, &lookup);
            assert_eq!(built.is_some(), want, "case {case} {mode:?}");
            assert!(built.is_none_or(|built| *built == *bytes), "case {case}");
            if mode == XScanByte::Sparse {
                sides[usize::from(want)] += 1;
            }
        }
        assert_eq!(*x_build_presence(&lookup, false), *bytes, "case {case}");
    }
    assert!(
        sides[0] > 0 && sides[1] > 0,
        "both sides of the sparse rule: {sides:?}"
    );
}

// No NCBI counterpart: the index made from the letters is the rolled one
// (`ComputeTableIndexIncremental` from `ComputeTableIndex`) for every byte value, and the
// presence bytes are the bits of `pv`.
#[test]
fn indexes_and_presence_equal_the_rolled_index_and_pv() {
    let mut rng = Random::xorshift(0x9e37_79b9_7f4a_7c15);
    let letters: Vec<u8> = (0..X_BLOCK + 2).map(|_| rng.next() as u8).collect();
    // Test protein: the first residues of E. coli AsnA (RefSeq NP_418200.1).
    let lookup = lookup_for(&[b"MKTAYIAKQRQISFVKSHFSRQ".to_vec()], 11);
    let presence = build_presence(&lookup, false);
    assert_eq!(presence.len(), X_MASK + 1);
    for ix in 0..=X_MASK {
        let bit = lookup
            .pv
            .get(ix >> PV_ARRAY_BTS)
            .is_some_and(|w| (w >> (ix & PV_ARRAY_MASK)) & 1 == 1);
        assert_eq!(presence[ix] == 1, bit, "index {ix}");
        assert!(
            presence[ix] == 0 || ix < lookup.backbone.len(),
            "index {ix}"
        );
    }
    let ends = [X_BLOCK - 1, X_BLOCK];
    for words in [1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 100]
        .into_iter()
        .chain(ends)
    {
        let block = &letters[..words + 2];
        // (vector, step): the plain loop, the vector form with `list`, and with the list by masks
        // (LOSAT_X_LISTSTEP).
        let mut forms = vec![(false, false)];
        if vector_detected() {
            forms.extend([(true, false), (true, true)]);
        }
        for (vector, step) in forms {
            let mut index = [MaybeUninit::<u16>::uninit(); X_BLOCK];
            let mut cand = [MaybeUninit::<u16>::uninit(); X_BLOCK];
            let n = run_candidates(vector, step, block, &presence, &mut index, &mut cand, 0);
            let mut rolled = ((block[0] as usize) << 5 | block[1] as usize) & X_MASK;
            let mut want = Vec::new();
            for k in 0..words {
                rolled = ((rolled << 5) | block[k + 2] as usize) & X_MASK;
                // SAFETY: the candidate stage wrote the index of each of the block's words.
                let ix = unsafe { index[k].assume_init() };
                assert_eq!(
                    ix as usize, rolled,
                    "word {k} of {words}, vector {vector} step {step}"
                );
                if presence[rolled] == 1 {
                    want.push(k as u16);
                }
            }
            // SAFETY: the first `n` entries were written.
            let got: Vec<u16> = cand[..n]
                .iter()
                .map(|c| unsafe { c.assume_init() })
                .collect();
            assert_eq!(got, want, "{words} words, vector {vector} step {step}");
        }
    }
}

// No NCBI counterpart: which form of LOSAT's scan runs.
/// The build for WebAssembly takes the vector forms for every table: the other tests run them only
/// where they are detected, and with the plain loops no report would differ.
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[test]
fn wasm_scans_with_the_vector_forms() {
    assert!(vector_detected());
    for name in [
        "LOSAT_X_TBNSCANBYTE",
        "LOSAT_X_BXSCANBYTE",
        "LOSAT_X_TBXSCANBYTE",
    ] {
        assert_eq!(x_mode(name), XScanByte::On { vector: true }, "{name}");
    }
    let tblastx = crate::algorithm::tblastx::x_scan_bf::x_tbx_scan_byte;
    for compact in [false, true] {
        assert_eq!(tblastx(compact), XScanByte::On { vector: true });
    }
}

// No NCBI counterpart: which form of LOSAT's scan runs.
/// The build for WebAssembly scans the compressed tables of word sizes 5 to 7 by blocks too
/// (LOSAT_X_CLUTBLOCK), with NCBI's starts and `scan_subject`'s calls: the tests of
/// `x_clut_scan_tests.rs`, called from this module, which CI's Wasm step runs.
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[test]
fn wasm_scans_compressed_tables_by_blocks() {
    use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::x_clut_scan::blocks;
    assert!(blocks::x_block_scan_on());
    blocks::tests::the_kept_digits_follow_the_table();
    blocks::tests::the_listing_equals_the_starts_ncbi_tests();
    blocks::tests::the_block_scan_equals_scan_subject_on_every_call();
}

/// `candidates_vector` (listing by masks when `step`) when `vector` (the caller asked
/// `vector_detected`), else `candidates`, with the list entry `T` of the block that starts
/// at `block_first`, after checking that every presence byte is 0 or 1 (the list forms'
/// precondition, `list`).
fn run_candidates<T: XCand>(
    vector: bool,
    step: bool,
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    assert!(
        presence.iter().all(|&byte| byte <= 1),
        "presence bytes other than 0 and 1"
    );
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if vector {
        assert!(vector_detected(), "vector forms on a CPU without them");
        // SAFETY: the vector forms were detected, and every presence byte is 0 or 1 (both checked
        // above).
        return unsafe {
            if step {
                vector::candidates_vector::<T, true>(letters, presence, index, cand, block_first)
            } else {
                vector::candidates_vector::<T, false>(letters, presence, index, cand, block_first)
            }
        };
    }
    assert!(!vector && !step, "no vector forms on this target");
    candidates(letters, presence, index, cand, block_first)
}

/// The list forms this machine runs, `(vector, step)` of `run_candidates`: the plain loop, and where
/// `vector_detected` the vector stage with `list` and with the list by masks (LOSAT_X_LISTSTEP).
fn list_forms() -> Vec<(bool, bool)> {
    let mut forms = vec![(false, false)];
    if vector_detected() {
        forms.extend([(true, false), (true, true)]);
    }
    forms
}

/// The candidates (as subject offsets, `XCand::s_off`) that `run_candidates` lists for the form
/// `(vector, step)`, the list entry `entry` (`ENTRIES`) and the block
/// of `letters` that starts at `block_first`.
fn listed(
    form: (bool, bool),
    entry: u8,
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    block_first: usize,
) -> Vec<u32> {
    fn of<T: XCand>(
        (vector, step): (bool, bool),
        letters: &[u8],
        presence: &[u8; X_MASK + 1],
        block_first: usize,
    ) -> Vec<u32> {
        let mut index = [MaybeUninit::<u16>::uninit(); X_BLOCK];
        let mut cand = [MaybeUninit::<T>::uninit(); X_BLOCK];
        let (ix, out) = (&mut index, &mut cand);
        let n = run_candidates(vector, step, letters, presence, ix, out, block_first);
        // SAFETY: the first `n` entries were written.
        cand[..n]
            .iter()
            .map(|c| unsafe { c.assume_init() }.s_off(block_first))
            .collect()
    }
    if entry == 0 {
        of::<u16>(form, letters, presence, block_first)
    } else {
        of::<XOff>(form, letters, presence, block_first)
    }
}

// No NCBI counterpart: every list form (`list`, and with the vector forms `list_mask`,
// the default of LOSAT_X_LISTSTEP) lists the words whose presence byte is 1, in order, on presence
// bytes of every density (none, 1 % to 90 %, every one), in whole blocks, in blocks of 1 to 7 words
// (no whole step) and of 1 to 7 words past whole steps, and the steps reach every mask of their
// eight bytes.
#[test]
fn list_forms_equal_the_presence_bytes_at_every_density() {
    let mut rng = Random::xorshift(0x6a09_e667_f3bc_c908);
    let forms = list_forms();
    let mut seen = [false; 1 << 8];
    let mut presence = Box::new([0u8; X_MASK + 1]);
    let mut compared = 0usize;
    for percent in [0, 1, 10, 30, 50, 90, 100] {
        for byte in presence.iter_mut() {
            *byte = u8::from(rng.below(100) < percent);
        }
        let tails = (1..8)
            .chain((1..8).map(|t| 8 + t))
            .chain((1..8).map(|t| X_BLOCK - 8 + t));
        let random = (0..200).map(|block| {
            if block % 4 == 0 {
                1 + rng.below(X_BLOCK)
            } else {
                X_BLOCK
            }
        });
        let lengths: Vec<usize> = tails.chain(random).collect();
        for words in lengths {
            let letters: Vec<u8> = (0..words + 2).map(|_| rng.next() as u8).collect();
            // The block's first subject offset (the `XOff` entries hold it, LOSAT_X_COPYHOLD).
            let block_first = rng.below(1 << 24);
            let mut bits = Vec::with_capacity(words);
            let mut want = Vec::new();
            for k in 0..words {
                let ix = ((letters[k] as usize) << 10
                    | (letters[k + 1] as usize) << 5
                    | letters[k + 2] as usize)
                    & X_MASK;
                bits.push(presence[ix]);
                if presence[ix] == 1 {
                    want.push((block_first + k) as u32);
                }
            }
            for step in bits.chunks_exact(8) {
                let mask = (0..8).fold(0, |m, j| m | (step[j] as usize) << j);
                seen[mask] = true;
            }
            for &form in &forms {
                for entry in ENTRIES {
                    let got = listed(form, entry, &letters, &presence, block_first);
                    assert_eq!(
                        got, want,
                        "{percent} % {words} words form {form:?} entry {entry}"
                    );
                }
            }
            compared += want.len();
        }
    }
    let missing = seen.iter().filter(|&&s| !s).count();
    assert_eq!(missing, 0, "masks never seen");
    assert!(compared > 50_000, "{compared} candidates compared");
}

// No NCBI counterpart: `X_MASK_POS` holds, for each of the 256 masks of a step, the positions of
// its set bits in ascending order (a walk over the bits), then zeros.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little"),
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[test]
fn mask_positions_are_the_set_bits_of_every_mask() {
    use vector::{MaskPositions, X_LIST_STEP, X_MASK_POS};
    assert_eq!(std::mem::size_of::<MaskPositions>(), 2048);
    assert_eq!(std::ptr::addr_of!(X_MASK_POS) as usize % 64, 0);
    for mask in 0..1usize << X_LIST_STEP {
        let set: Vec<u8> = (0..X_LIST_STEP as u8)
            .filter(|&j| (mask >> j) & 1 == 1)
            .collect();
        let row = &X_MASK_POS.0[mask];
        assert_eq!(&row[..set.len()], &set[..], "mask {mask:#010b}");
        assert!(
            row[set.len()..].iter().all(|&j| j == 0),
            "mask {mask:#010b}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-115 (the copy of an
// overflow chain).
// Not a port of an NCBI unit case: the chain that ends the overflow array, of a length that is
// not a multiple of four, is copied exactly (the vector form then writes its last pairs one by
// one instead of reading past the array), with offset arrays from the longest chain up (as
// `x_scan_unit`'s: a smaller one would never hold the longest cell, and NCBI's loop would stop
// at that word on every call).
#[test]
fn the_last_overflow_chain_is_copied_exactly() {
    let mut rng = Random::xorshift(0x5851_f42d_4c95_7f2d);
    let mut tails = 0usize;
    for case in 0..64 {
        let queries: Vec<Vec<u8>> = (0..1 + case % 5)
            .map(|_| {
                let len = 30 + rng.below(600);
                (0..len).map(|_| AMINO[rng.below(AMINO.len())]).collect()
            })
            .collect();
        let lookup = lookup_for(&queries, [11, 12, 13][case % 3]);
        let Some((ix, cell)) = lookup
            .backbone
            .iter()
            .enumerate()
            .filter(|(_, cell)| cell.num_used as usize > AA_HITS_PER_CELL)
            .max_by_key(|(_, cell)| cell.cursor())
        else {
            continue;
        };
        let hits = cell.num_used as usize;
        let cursor = cell.cursor();
        if cursor + hits != lookup.overflow.len() || hits.is_multiple_of(4) {
            continue;
        }
        tails += 1;
        let presence = build_presence(&lookup, false);
        // The chain's word three times, then the sentinel.
        let word = [(ix >> 10) as u8, ((ix >> 5) & 31) as u8, (ix & 31) as u8];
        let mut subject: Vec<u8> = word.repeat(3);
        subject.push(0);
        let longest = lookup.longest_chain.max(1) as usize;
        for array_size in [
            longest,
            longest + 1,
            longest + hits,
            3 * longest,
            4096 + longest,
            32768 + longest,
            longest * 1024,
        ] {
            let range = (0, subject.len() as i32 - 4);
            let want = calls(&lookup, &presence, &subject, range, array_size, None);
            assert!(
                want[0].0.len() >= hits,
                "case {case}: the chain was not copied"
            );
            let mut forms = vec![(false, false, false)];
            if vector_detected() {
                forms.extend([
                    (true, false, false),
                    (true, true, false),
                    (true, true, true),
                ]);
            }
            for form in with_entries(&forms) {
                for resume in [false, true] {
                    let got = calls_held(
                        &lookup,
                        &presence,
                        &subject,
                        range,
                        array_size,
                        Some(form),
                        resume,
                    );
                    assert_eq!(
                        got, want,
                        "case {case} array_size {array_size} form {form:?} resume {resume}"
                    );
                }
            }
        }
    }
    assert!(tails >= 4, "{tails} tables whose last chain ends the array");
}

/// Where `copy_block` leaves the cells of up to `AA_HITS_PER_CELL` hits for a candidate of
/// `cand[first..n]` (the room of `room_for_rest`, computed at the start and again after every
/// larger cell or tested candidate): `[ran out, larger cell fit and room held, larger cell fit
/// and room lost, larger cell did not fit]`. A statement of the rule, made from the
/// candidates' hit counts, to show which exits a case reaches.
fn copy_exits(hits: &[i32], first: usize, totalhits: i32, array_size: i32, exits: &mut [usize; 4]) {
    let left = |t: i32, i: usize| t as usize + AA_HITS_PER_CELL * (hits.len() - i);
    let (mut i, mut t) = (first, totalhits);
    while i < hits.len() {
        if left(t, i) <= array_size as usize {
            while i < hits.len() && hits[i] as usize <= AA_HITS_PER_CELL {
                t += hits[i];
                i += 1;
            }
            if i == hits.len() {
                exits[0] += 1;
                return;
            }
            if hits[i] > array_size - t {
                exits[3] += 1;
                return;
            }
            t += hits[i];
            i += 1;
            if i < hits.len() {
                exits[if left(t, i) <= array_size as usize {
                    1
                } else {
                    2
                }] += 1;
            }
        } else {
            if hits[i] > array_size - t {
                return;
            }
            t += hits[i];
            i += 1;
        }
    }
}

/// The block of `held` (positions, of the block that starts at `block_first`) with the list entries
/// of LOSAT_X_COPYHOLD: the words' subject offsets (`XOff`).
fn wide_held<'a>(held: &XScanHeldOf<'a, u16>, block_first: usize) -> XScanHeldOf<'a, XOff> {
    let mut wide = XScanHeldOf::<XOff>::new(held.table);
    wide.index = held.index;
    for i in 0..held.n {
        // SAFETY: `cand[..n]` of `held` was written.
        let k = unsafe { held.cand[i].assume_init() } as usize;
        wide.cand[i] = MaybeUninit::new(XOff::of(k, block_first));
    }
    wide.n = held.n;
    wide
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:91-123 (the statements
// compared against, cited at `copy_block`). Not a port of an NCBI unit case: the copy stage of
// every form, called on hand-made tables and blocks (cells of 1-3 hits, chains of 4-64 hits,
// the last chain ending the overflow array, in half the cases with fewer hits than a run of
// `X_CHAIN_RUN`, blocks of 1-256 words, offset arrays that stop the
// copy, resumed blocks), returns NCBI's total and stopping word and writes NCBI's pairs, and
// nothing before `totalhits` or past the slack; the cases reach every exit of the loop of the
// small cells (`copy_exits`), chains past a run and chains too near the overflow array's end.
#[test]
fn the_copy_stage_equals_ncbis_statements_at_every_exit() {
    let mut rng = Random::xorshift(0x4f1b_bcdc_bfa5_3e0b);
    // (vector, two), each with every list entry (`ENTRIES`, LOSAT_X_COPYHOLD).
    let forms: Vec<(bool, bool)> = if vector_detected() {
        vec![(false, false), (true, false), (true, true)]
    } else {
        vec![(false, false)]
    };
    let mut exits = [0usize; 4];
    let (mut stops, mut chains, mut past_run, mut near_end, mut full_blocks) = (0, 0, 0, 0, 0);
    // The scratch of a scan (`XScanHeldOf`) for the blocks below. `copy_any` reads the cells from
    // the `Table` of each case, never the table the scratch was made for.
    let lookup = lookup_for(&[b"MKTAYIAKQRQISFVKSHFSRQ".to_vec()], 11);
    let presence = x_build_presence(&lookup, false);
    let scratch = XByteTable::new(&lookup, &presence);
    for case in 0..3000 {
        // A table of 48 cells: 1-3 hits, or a chain of 4-64 hits in the overflow array (the
        // last one ends it in every other case).
        let small_tenths = [9, 7, 5, 2][case % 4];
        let mut backbone = vec![BackboneCell::default(); 48];
        let mut overflow: Vec<i32> = Vec::new();
        for cell in &mut backbone {
            if rng.below(10) < small_tenths {
                cell.num_used = 1 + rng.below(AA_HITS_PER_CELL) as i32;
                for e in &mut cell.entries {
                    *e = rng.below(100_000_i32);
                }
            } else {
                cell.num_used = 4 + rng.below(61_i32);
                cell.set_cursor(overflow.len());
                overflow.extend((0..cell.num_used).map(|_| rng.below(100_000_i32)));
            }
        }
        // In cases 0-3 of every 8 (each share of small cells, with and without the -1 entries
        // below) the last chain gets 4 to `X_CHAIN_RUN - 1` hits: a run of `X_CHAIN_RUN` from
        // its start then passes the overflow array's end unless the -1 entries make up the rest,
        // and the copy takes the path of the chains near the end (`near_end`); of chains of 4-64
        // hits drawn as above only a third is shorter than a run.
        if case % 8 < 4 {
            if let Some(last) = backbone
                .iter_mut()
                .rfind(|cell| cell.num_used as usize > AA_HITS_PER_CELL)
            {
                let hits = 4 + rng.below(X_CHAIN_RUN - 4);
                last.num_used = hits as i32;
                overflow.resize_with(last.cursor() + hits, || rng.below(100_000_i32));
            }
        }
        if case % 2 == 0 {
            overflow.extend(std::iter::repeat_n(-1, rng.below(8)));
        }
        let table = Table {
            backbone: backbone.as_ptr(),
            overflow: overflow.as_ptr(),
            overflow_len: overflow.len(),
            layout: XFull,
        };
        // A block: the cell of each word, and the words that are candidates, ascending.
        let words = if case % 5 == 0 {
            X_BLOCK
        } else {
            1 + rng.below(X_BLOCK)
        };
        full_blocks += usize::from(words == X_BLOCK);
        let mut held = XScanHeldOf::<u16>::new(scratch);
        for k in 0..words {
            held.index[k] = MaybeUninit::new(rng.below(backbone.len()) as u16);
        }
        let density = 1 + rng.below(100);
        let mut n = 0;
        for k in 0..words {
            if rng.below(100) < density || k + 1 == words {
                held.cand[n] = MaybeUninit::new(k as u16);
                n += 1;
            }
        }
        held.n = n;
        let cand: Vec<usize> = held.cand[..n]
            .iter()
            // SAFETY: `cand[..n]` was written above.
            .map(|c| unsafe { c.assume_init() } as usize)
            .collect();
        let cells: Vec<&BackboneCell> = cand
            .iter()
            // SAFETY: the index of every word of the block was written above.
            .map(|&k| &backbone[unsafe { held.index[k].assume_init() } as usize])
            .collect();
        let hits: Vec<i32> = cells.iter().map(|cell| cell.num_used).collect();
        let longest = *hits.iter().max().unwrap() as usize;
        // Offset arrays from none to more than the block needs; in every fifth case room for
        // three hits of each of the last few candidates and a few more (a larger cell may then
        // not fit).
        let mut first = if case % 3 == 0 { rng.below(n) } else { 0 };
        let (array_size, totalhits) = if case % 5 == 1 {
            first = n - 1 - rng.below(n.min(8));
            let totalhits = rng.below(64);
            let room = AA_HITS_PER_CELL * (n - first) + rng.below(24);
            ((totalhits + room) as i32, totalhits as i32)
        } else {
            let array_size = match rng.below(4) {
                0 => rng.below(4),
                1 => rng.below(64),
                2 => 64 + rng.below(1024),
                _ => 3 * X_BLOCK + longest + rng.below(4096),
            };
            (array_size as i32, rng.below(array_size + 1) as i32)
        };
        let block_first = rng.below(1 << 20);
        // The same block with LOSAT_X_COPYHOLD's entries: the words' subject offsets.
        let wide = wide_held(&held, block_first);
        // NCBI's statements (c++/src/algo/blast/core/blast_aascan.c:91-123) from candidate `first`.
        let (mut want, mut total, mut stop) = (Vec::new(), totalhits, None);
        for (i, cell) in cells.iter().enumerate().skip(first) {
            let s_off = (block_first + cand[i]) as u32;
            let numhits = cell.num_used;
            if numhits > array_size - total {
                stop = Some(s_off);
                break;
            }
            for j in 0..numhits as usize {
                let q_off = if numhits as usize <= AA_HITS_PER_CELL {
                    cell.entries[j]
                } else {
                    overflow[cell.cursor() + j]
                };
                want.push((q_off as u32, s_off));
            }
            if numhits as usize > AA_HITS_PER_CELL {
                chains += 1;
                past_run += usize::from(numhits as usize > X_CHAIN_RUN);
                near_end += usize::from(cell.cursor() + X_CHAIN_RUN > overflow.len());
            }
            total += numhits;
        }
        stops += usize::from(stop.is_some());
        copy_exits(&hits, first, totalhits, array_size, &mut exits);
        let before = BlastOffsetPair {
            q_off: 0x0bad_cafe,
            s_off: 0x0dd_ba11,
        };
        let guard = BlastOffsetPair {
            q_off: 0xdead_beef,
            s_off: 0xfeed_f00d,
        };
        let end = array_size as usize + X_SCAN_BYTE_SLACK;
        for (&(vector, two), entry) in forms
            .iter()
            .flat_map(|f| ENTRIES.iter().map(move |&e| (f, e)))
        {
            let mut pairs = vec![before; end];
            pairs.resize(end + 2 * X_SCAN_BYTE_SLACK, guard);
            let p = pairs.as_mut_ptr();
            // SAFETY: every candidate's cell is in `backbone`; `pairs` has `array_size +
            // X_SCAN_BYTE_SLACK` entries; the vector forms only where detected.
            let got = unsafe {
                match entry {
                    0 => copy_any(
                        vector,
                        two,
                        &table,
                        p,
                        &held,
                        first,
                        block_first,
                        totalhits,
                        array_size,
                    ),
                    _ => copy_any(
                        vector,
                        two,
                        &table,
                        p,
                        &wide,
                        first,
                        block_first,
                        totalhits,
                        array_size,
                    ),
                }
            };
            let what = format!("case {case} form {:?} entry {entry}", (vector, two));
            assert_eq!(got, (total, stop), "{what}");
            let written: Vec<(u32, u32)> = pairs[totalhits as usize..total as usize]
                .iter()
                .map(|pair| (pair.q_off, pair.s_off))
                .collect();
            assert_eq!(written, want, "{what}");
            let is =
                |p: &BlastOffsetPair, q: BlastOffsetPair| (p.q_off, p.s_off) == (q.q_off, q.s_off);
            assert!(
                pairs[..totalhits as usize].iter().all(|p| is(p, before)),
                "{what}"
            );
            assert!(pairs[end..].iter().all(|p| is(p, guard)), "{what}");
        }
    }
    // Every exit of the loop of the small cells, stops, and chains of every kind.
    assert!(exits.iter().all(|&e| e >= 100), "exits {exits:?}");
    assert!(stops >= 500, "{stops} stops");
    assert!(chains >= 10_000, "{chains} chains");
    assert!(past_run >= 2_000, "{past_run} chains past a run");
    assert!(near_end >= 300, "{near_end} chains near the overflow end");
    assert!(full_blocks >= 300, "{full_blocks} blocks of X_BLOCK words");
}

// No NCBI counterpart: the kept presence bytes follow the table (a new table, also one at a
// freed table's address, gets its own).
#[test]
fn presence_bytes_are_rebuilt_for_another_table() {
    let one = Arc::new(lookup_for(&[b"MKTAYIAKQRQISFVKSHFSRQ".to_vec()], 11));
    let two = Arc::new(lookup_for(&[b"WWWWCCCCHHHHMMMM".to_vec()], 11));
    let same = |table: &Arc<BlastAaLookupTable>| {
        let bytes = presence_bytes(XScanByte::On { vector: false }, table);
        assert_eq!(
            *bytes.expect("this mode takes every table"),
            *build_presence(table, false)
        );
    };
    same(&one);
    same(&two);
    same(&one);
    drop(one);
    let three = Arc::new(lookup_for(&[b"PPPPGGGGAAAA".to_vec()], 11));
    same(&three);
}

// No NCBI counterpart: a table is sparse when at most three tenths of its backbone cells have
// hits; the table of one random protein of 400 letters is (0.21 at threshold 13), that of 64 is
// not (0.54), and `XScanByte::Sparse` scans only the sparse one this way.
#[test]
fn one_protein_makes_a_sparse_table_and_many_do_not() {
    let mut rng = Random::xorshift(0x0bad_5eed_1234_5678);
    let mut protein = || -> Vec<u8> { (0..400).map(|_| AMINO[rng.below(AMINO.len())]).collect() };
    let one = Arc::new(lookup_for(&[protein()], 13));
    let many = Arc::new(lookup_for(
        &(0..64).map(|_| protein()).collect::<Vec<_>>(),
        11,
    ));
    for (table, want) in [(&one, true), (&many, false)] {
        let bytes = build_presence(table, false);
        let ones = bytes.iter().filter(|&&b| b == 1).count();
        let cells = table.backbone.len();
        assert_eq!(sparse(table), ones * 10 <= cells * X_SPARSE_TENTHS);
        assert_eq!(sparse(table), want, "{ones} of {cells} cells");
        assert_eq!(x_presence(XScanByte::Sparse, table).is_some(), want);
        let mode = XScanByte::On { vector: false };
        assert!(x_presence(mode, table).is_some(), "{mode:?}");
        assert!(x_presence(XScanByte::Off, table).is_none());
    }
}

// No NCBI counterpart: no translated frame or database sequence holds a letter code above 27
// (ncbistdaa has 28); the index from the letters directly equals the rolled index for any bytes
// (module text), so every form gives the reference scan's pairs and `s_range[1]` on such bytes.
#[test]
fn x_scan_byte_equals_ncbi_scan_on_letters_past_the_alphabet() {
    let mut rng = Random::xorshift(0x0bad_5eed_1234_5678);
    let forms = with_entries(if vector_detected() {
        &[
            (false, false, false),
            (true, false, false),
            (true, true, true),
        ]
    } else {
        &[(false, false, false)]
    });
    let queries: Vec<Vec<u8>> = (0..3)
        .map(|_| (0..300).map(|_| AMINO[rng.below(AMINO.len())]).collect())
        .collect();
    let lookup = lookup_for(&queries, 11);
    let presence = x_build_presence(&lookup, false);
    let longest = lookup.longest_chain.max(1) as usize;
    let mut compared = 0usize;
    for top_only in [true, false] {
        let subject: Vec<u8> = (0..2_000)
            .map(|_| {
                if top_only {
                    28 + rng.below(228) as u8
                } else {
                    rng.below(256) as u8
                }
            })
            .collect();
        let range = (0, subject.len() as i32 - 3);
        for array_size in [longest, 4096 + longest] {
            let want = calls(&lookup, &presence, &subject, range, array_size, None);
            for &form in &forms {
                let got = calls(&lookup, &presence, &subject, range, array_size, Some(form));
                assert_eq!(got, want, "form {form:?} array_size {array_size}");
            }
            compared += want.iter().map(|(pairs, _)| pairs.len()).sum::<usize>();
        }
    }
    assert!(compared > 1_000, "{compared} pairs compared");
}

/// One call of the plain form of `scan` with `presence` on `lookup`, `subject` and `range`.
fn scan_once(
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    range: (i32, i32),
) -> i32 {
    let mut pairs = vec![BlastOffsetPair::default(); 8 + X_SCAN_BYTE_SLACK];
    let mut scan_range = [0, range.0, range.1];
    let mut held = XScanHeldOf::<u16>::new(XByteTable::new(lookup, presence));
    scan(
        false,
        false,
        false,
        subject,
        &mut pairs,
        8,
        &mut scan_range,
        &mut held,
        XNoBase,
    )
}

// No NCBI counterpart: the scan checks its range as the reference scan does
// (`assert_scan_range_bounds`); it took a negative first offset as an empty range before.
#[test]
#[should_panic(expected = "negative subject scan offset")]
fn x_scan_byte_stops_on_a_negative_range() {
    let lookup = lookup_for(&[b"MKTAYIAKQRQISFVKSHFSRQ".to_vec()], 11);
    let presence = x_build_presence(&lookup, false);
    scan_once(&lookup, &presence, &[1u8; 10], (-1, 3));
}

#[test]
#[should_panic(expected = "subject scan range exceeds subject slice")]
fn x_scan_byte_stops_on_a_range_past_the_subject() {
    let lookup = lookup_for(&[b"MKTAYIAKQRQISFVKSHFSRQ".to_vec()], 11);
    let presence = x_build_presence(&lookup, false);
    scan_once(&lookup, &presence, &[1u8; 10], (0, 8));
}

// No NCBI counterpart: presence bytes made from a table of more backbone cells than the scanned
// one (here its compacted copy) could list a candidate past the scanned backbone; the pair is
// refused before any scan (`XByteTable::new`, which every scan's table goes through). The
// subject's words have no hit, so the scan before this check returned 0.
#[test]
#[should_panic(expected = "presence bytes of a table of")]
fn x_scan_byte_stops_on_presence_bytes_of_a_larger_table() {
    let query = b"MKTAYIAKQRQISFVKSHFSRQ".to_vec();
    let lookup = lookup_for(std::slice::from_ref(&query), 11);
    let presence = x_build_presence(&lookup, false);
    let mut compact = lookup_for(&[query], 11);
    x_compact(&mut compact);
    assert!(compact.backbone.len() < lookup.backbone.len());
    scan_once(&compact, &presence, &[0u8; 10], (0, 7));
}

// No NCBI counterpart: a compacted table's bytes name cells by rank, so they are refused for a table
// of the full backbone, as are a full table's bytes for a compacted one, and bytes that name more or
// fewer cells than the table has (`XByteTable::new`, `compact`).
#[test]
#[cfg_attr(panic = "abort", ignore = "catches a panic: the build aborts on panic")]
fn presence_bytes_of_the_other_layout_or_size_are_refused() {
    let query = b"MKTAYIAKQRQISFVKSHFSRQ".to_vec();
    let lookup = lookup_for(std::slice::from_ref(&query), 11);
    let full = x_build_presence(&lookup, false);
    let compacted = |query: &[u8]| {
        let mut compact = lookup_for(&[query.to_vec()], 11);
        x_compact(&mut compact);
        let presence = x_build_presence(&compact, true);
        (compact, presence)
    };
    let (compact, presence) = compacted(&query);
    let (smaller, other) = compacted(&query[..12]);
    let refused =
        |make: &dyn Fn()| std::panic::catch_unwind(std::panic::AssertUnwindSafe(make)).is_err();
    assert!(!refused(&|| {
        XByteTable::new(&lookup, &full);
    }));
    assert!(!refused(&|| {
        XByteTable::compact(&compact, &presence);
    }));
    assert!(refused(&|| {
        XByteTable::new(&lookup, &presence);
    }));
    assert!(refused(&|| {
        XByteTable::compact(&compact, &full);
    }));
    assert!(refused(&|| {
        XByteTable::compact(&compact, &other);
    }));
    assert!(refused(&|| {
        XByteTable::compact(&smaller, &presence);
    }));
    // A table of the full backbone has more cells than presence bits.
    assert!(refused(&|| {
        x_build_presence(&lookup, true);
    }));
}

// No NCBI counterpart: the bytes of a compacted table carry the presence words and ranks they were
// made with, so every byte of 1 has a rank below their own number of cells, which `compact` compares
// with the table's: another table's bytes give wrong hits, not a read past the backbone.
#[test]
fn the_bytes_of_a_compacted_table_rank_their_own_cells() {
    for query in [&b"MKTAYIAKQRQISFVKSHFSRQ"[..], b"MKTAYIAKQRQI", b"WWWWWW"] {
        let mut compact = lookup_for(&[query.to_vec()], 11);
        x_compact(&mut compact);
        let presence = x_build_presence(&compact, true);
        let words = presence.rank.as_deref().expect("a compacted table's");
        let mut next = 0;
        for (ix, _) in presence.iter().enumerate().filter(|(_, &byte)| byte == 1) {
            let [bits, before] = words[ix >> PV_ARRAY_BTS];
            let below = bits & ((1u32 << (ix & PV_ARRAY_MASK)) - 1);
            assert_eq!(before + below.count_ones(), next, "index {ix}");
            next += 1;
        }
        assert!(next > 0);
        assert_eq!(next as usize, compact.backbone.len());
    }
}
