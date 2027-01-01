use super::*;
use crate::algorithm::tblastx::subjects::XReadFailure;
use crate::algorithm::tblastx::translation::{Frame, OwnedFrame};
use crate::utils::stop::{Stop, StopSignal};

/// A frame of amino acids (NCBISTDAA codes) with its sentinels.
fn frame<L: From<Vec<u8>>>(frame: i8, residues: &[u8]) -> Frame<L> {
    let mut aa_seq = Vec::with_capacity(residues.len() + 2);
    aa_seq.push(0);
    aa_seq.extend_from_slice(residues);
    aa_seq.push(0);
    Frame {
        frame,
        aa_seq: aa_seq.into(),
        aa_seq_nomask: None,
        aa_len: residues.len(),
        orig_len: residues.len() * 3 + 2,
        seg_masks: Vec::new(),
    }
}

/// xorshift64*, for reproducible random residues.
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Residues from `alphabet`, with stretches copied from `source` (shared diagonals: long
/// extensions, right extensions and later hits on their cells).
fn residues(rng: &mut Rng, len: usize, alphabet: &[u8], source: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(len);
    while out.len() < len {
        if !source.is_empty() && rng.below(3) == 0 {
            let at = rng.below(source.len() as u64) as usize;
            let take = (rng.below(60) as usize + 5).min(source.len() - at);
            out.extend_from_slice(&source[at..at + take]);
        } else {
            out.push(alphabet[rng.below(alphabet.len() as u64) as usize]);
        }
    }
    out.truncate(len);
    out
}

fn aa(s: &str) -> Vec<u8> {
    s.bytes()
        .map(crate::utils::matrix::aa_char_to_ncbistdaa)
        .collect()
}

// No NCBI counterpart: the rule's arithmetic (module doc).
#[test]
fn the_partition_cuts_only_groups_wider_than_a_slice() {
    assert_eq!(x_partition(&[(1, 101), (102, 150)], 100, 0), None);
    let parts = x_partition(&[(1, 102), (103, 150)], 100, 0).expect("a cut");
    assert_eq!(parts, vec![vec![1, 51], vec![103]]);
    // Equal slices, the last ending at the group's end.
    let parts = x_partition(&[(10, 1010)], 300, 0).expect("a cut");
    assert_eq!(parts, vec![vec![10, 260, 510, 760]]);
    // At most X_QSLICE_MAX_SLICES slices; strictly ascending starts.
    let parts = x_partition(&[(0, 1_000_000)], 2, 0).expect("a cut");
    assert_eq!(parts[0].len() as u64, X_QSLICE_MAX_SLICES);
    assert!(parts[0].windows(2).all(|w| w[0] < w[1]));
    // A group shorter than the cap of slices: one letter each.
    let parts = x_partition(&[(5, 9)], 1, 0).expect("a cut");
    assert_eq!(parts, vec![vec![5, 6, 7, 8]]);
    // An empty group stays one slice.
    assert_eq!(x_partition(&[(7, 7)], 2, 0), None);
    // The built-in rule's bound: only the groups of at least `min_len` letters are cut.
    assert_eq!(x_partition(&[(0, 1000), (1000, 1500)], 100, 1001), None);
    let parts = x_partition(&[(0, 1000), (1000, 1500)], 100, 600).expect("a cut");
    assert_eq!(parts[0].len(), 10);
    assert_eq!(parts[1], vec![1000]);
}

// No NCBI counterpart: the built-in rules (module doc): from which span each target cuts a group,
// at which threads, and the rule this build takes.
#[test]
fn the_built_in_rules_cut_from_their_bounds() {
    let cuts = |rule: XSliceRule, letters: i32, threads: usize| {
        x_partition(&[(1, 1 + letters)], rule.letters, rule.min_len(threads)).is_some()
    };
    // x86-64: the span times the threads, 6 Mi letters.
    for (threads, least) in [
        (1, 6 << 20),
        (4, 1536 << 10),
        (8, 768 << 10),
        (16, 384 << 10),
    ] {
        assert!(cuts(X_RULE_X86_64, least, threads), "{threads}");
        assert!(!cuts(X_RULE_X86_64, least - 1, threads), "{threads}");
    }
    // aarch64: the span alone, 640 Ki letters.
    let least = 640 << 10;
    for threads in [1, 4, 16, 128] {
        assert!(cuts(X_RULE_AARCH64, least, threads), "{threads}");
        assert!(!cuts(X_RULE_AARCH64, least - 1, threads), "{threads}");
    }
    // However many the threads, never a group that one slice holds.
    let slice = X_QSLICE_LETTERS as i32;
    assert!(!cuts(X_RULE_X86_64, slice, 1 << 20));
    assert!(cuts(X_RULE_X86_64, slice + 1, 1 << 20));
    let expected = match std::env::consts::ARCH {
        "x86_64" => Some(X_RULE_X86_64),
        "aarch64" => Some(X_RULE_AARCH64),
        _ => None,
    };
    assert_eq!(X_BUILT_IN, expected);
}

// No NCBI counterpart: the cut of the lookup locations (module doc, item 5): every word start of
// every location goes to exactly one piece, in the slice that holds it, in list order, for
// words of 2, 3 and 4 letters (`-word_size`).
#[test]
fn slice_locations_keep_every_word_once_in_its_slice() {
    let mut rng = Rng(0x51ce_0000_1234_abcd);
    for round in 0..3000 {
        let wl = [3i32, 2, 4][round % 3];
        let a = rng.below(50) as i32;
        let b = a + 1 + rng.below(400) as i32;
        let k = 1 + rng.below(8) as usize;
        let mut parts: Vec<i32> = vec![a];
        let mut cuts: Vec<i32> = (1..k)
            .map(|_| a + 1 + rng.below((b - a) as u64) as i32)
            .collect();
        cuts.sort_unstable();
        cuts.dedup();
        cuts.retain(|&c| c > a && c < b);
        parts.extend(cuts);
        let mut locations = Vec::new();
        let mut at = a;
        while at < b {
            let from = at + rng.below(4) as i32;
            let to = (from + rng.below(30) as i32).min(b - 1);
            if from <= to {
                locations.push((from, to));
            }
            at = to + 1 + rng.below(3) as i32;
        }
        let pieces = x_slice_locations(&locations, &parts, wl);
        let starts = |list: &[(i32, i32)]| -> Vec<i32> {
            list.iter()
                .flat_map(|&(from, to)| from..=(to - wl + 1))
                .collect()
        };
        let mut all = Vec::new();
        for (j, list) in pieces.iter().enumerate() {
            let lo = parts[j];
            let hi = parts.get(j + 1).copied().unwrap_or(i32::MAX);
            for &(from, to) in list {
                assert!(to - from + 1 >= wl, "a piece holds a word");
                assert!(
                    locations.iter().any(|&(f, t)| f <= from && to <= t),
                    "a piece lies in a location"
                );
                for s in from..=(to - wl + 1) {
                    assert!(
                        j == 0 && s < lo || (lo <= s && s < hi),
                        "word {s} in slice {j}"
                    );
                }
            }
            let mut ordered = starts(list);
            let sorted = ordered.windows(2).all(|w| w[0] < w[1]);
            assert!(sorted, "slice {j}: list order is offset order");
            all.append(&mut ordered);
        }
        all.sort_unstable();
        assert_eq!(all, starts(&locations));
    }
}

// No NCBI counterpart: one instance of the scan in slices by the bits of `variant`: batched
// extensions (2), the prefetch (1), the branch-free hit loop of LOSAT_X_TBXHITBF (4); `SENT`:
// the extensions of LOSAT_X_TBXUNGAPSENT (for a unit `x_unit_sent` accepts).
fn scan_sliced_variant<S: XInitSink, M: TbxScore, const SENT: usize>(
    pp: &XPairPar<M>,
    variant: usize,
    sliced: &XSliced,
    unit: &XUnit,
    inp: &XSubject<'_>,
    scratch: &mut XScratch,
    got: &mut S,
) {
    match variant {
        0 => pp.scan_unit_sliced_hits::<_, false, false, false, false, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        1 => pp.scan_unit_sliced_hits::<_, false, true, false, false, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        2 => pp.scan_unit_sliced_hits::<_, true, false, false, false, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        3 => pp.scan_unit_sliced_hits::<_, true, true, false, false, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        4 => pp.scan_unit_sliced_hits::<_, false, false, true, true, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        5 => pp.scan_unit_sliced_hits::<_, false, true, true, true, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        6 => pp.scan_unit_sliced_hits::<_, true, false, true, true, SENT>(
            sliced, unit, inp, scratch, got,
        ),
        _ => pp.scan_unit_sliced_hits::<_, true, true, true, true, SENT>(
            sliced, unit, inp, scratch, got,
        ),
    }
}

// No NCBI counterpart: compares the scan in slices with `scan_unit` on the same units (module
// doc, items 1-4), for slices built directly and filtered (item 5), with and without the
// batched extensions, the prefetch and the branch-free hit loop (LOSAT_X_TBXHITBF).
#[test]
fn slices_equal_scan_unit() {
    slices_check(Blosum62Score, 0x5eed_51ce_0123_4567);
}

// No NCBI counterpart: `slices_equal_scan_unit` for a search of 2-letter words (`-word_size
// 2`, the other matrices' instance; SC10b PR-2): the slices of the direct builder at that word
// length, the sentinel walks of 2-letter words (`SENT` = 2).
#[test]
fn slices_of_2_letter_words_equal_scan_unit() {
    use crate::algorithm::tblastx::scoring::MatrixScore;
    for (i, matrix) in [ScoringMatrix::Blosum62, ScoringMatrix::Pam30]
        .into_iter()
        .enumerate()
    {
        let scores = MatrixScore::with_word(matrix, 2);
        slices_check(scores, 0x2b17_51ce_0000_0001 + i as u64);
    }
}

/// The checks of `slices_equal_scan_unit` for the search of `sc` (its matrix and word length).
fn slices_check<M: TbxScore>(sc: M, seed: u64) {
    let alphabet = aa("ACDEKLMNPQRSTVWY");
    let narrow = aa("AKLE");
    let (matrix, word) = (sc.matrix(), sc.word());
    let params = lookup_protein_params_ungapped(matrix);
    let serial = crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let mut rng = Rng(seed);
    let mut records = 0usize;
    let mut cut_groups = 0usize;
    // LOSAT_X_TBXUNGAPSENT: the units, those whose chunk is the whole frame, and those that took
    // the sentinel walks.
    let (mut units, mut whole_units, mut sent_units) = (0usize, 0usize, 0usize);
    let on = x_tbx_sent_contexts(std::iter::empty());
    for case in 0..12 {
        let abc = if case % 3 == 2 { &narrow } else { &alphabet };
        let q_len = 200 + rng.below(500) as usize;
        let frames: Vec<QueryFrame> = [1i8, 2, 3, -1, -2, -3]
            .iter()
            .map(|&f| frame(f, &residues(&mut rng, q_len, abc, &[])))
            .collect();
        let source: Vec<u8> = frames
            .iter()
            .flat_map(|f| f.aa_seq[1..f.aa_len + 1].to_vec())
            .collect();
        let s_len = 300 + rng.below(600) as usize;
        let s_frames: Vec<OwnedFrame> = if case % 4 == 3 {
            frames
                .iter()
                .map(|f| frame(f.frame, &f.aa_seq[1..=f.aa_len]))
                .collect()
        } else {
            [1i8, 2, 3, -1, -2, -3]
                .iter()
                .map(|&f| frame(f, &residues(&mut rng, s_len, abc, &source)))
                .collect()
        };
        let queries = [frames.clone()];
        let threshold = 11;
        let (lookup, contexts) = crate::algorithm::tblastx::lookup::build_ncbi_lookup_for_profile(
            &queries, threshold, &params, true, matrix, word,
        );
        let starts = group_starts(&contexts, X_MAX_GROUPS);
        // Every fourth case cuts no group (one slice each, as a group of a cut batch that is
        // not cut).
        let spans = x_group_spans(&contexts, &starts);
        let width = [7usize, 60, 150, 1000][case % 4];
        let parts = x_partition(&spans, width, 0)
            .unwrap_or_else(|| spans.iter().map(|&(a, _)| vec![a]).collect());
        let filtered = build_sliced(&lookup, &parts);
        let q = XPairLutQuery::x_prepare_for(&queries, threshold, true, matrix, word)
            .expect("direct builder");
        let direct = lut_direct_sliced(&q, &starts, &parts, &serial, false).expect("groups");
        lut_shadow_compare(Some(&direct), Some(&filtered));
        cut_groups += direct.iter().filter(|g| g.slices.len() > 1).count();
        let groups = build_groups(&lookup, &contexts, X_MAX_GROUPS);
        // The stub's longest_chain over the slices is the full table's.
        let (stub, _) = q.x_into_stub(tables(&direct));
        assert_eq!(stub.longest_chain, lookup.longest_chain);
        for (g, s) in groups.iter().zip(&direct) {
            assert_eq!((g.q_min, g.q_max), (s.q_min, s.q_max), "group bounds");
            assert_eq!(g.lookup.longest_chain > 0, s.has_entries());
        }
        let cutoff_scores: Vec<i32> = (0..contexts.len())
            .map(|i| 10 + (i as i32 % 4) * 3)
            .collect();
        let x_dropoff_per_context: Vec<i32> = (0..contexts.len())
            .map(|i| [7, 16, 30, 200][i % 4])
            .collect();
        let pp = XPairPar {
            groups,
            stub: false,
            // As `prepare` decides it.
            sent: sc.x_sent_walks()
                && x_tbx_sent_contexts(contexts.iter().map(|c| c.aa_seq.as_slice())),
            sc,
            sliced: Some(direct),
            mask_rule: None,
            extents: Vec::new(),
            ctx_of: x_ctx_table(&lookup, true),
        };
        let window = [40, 3 + BATCH as i32, 64][case % 3];
        let inp = XSubject {
            s_frames_preliminary: &s_frames,
            s_frames: &s_frames,
            contexts: &contexts,
            cutoff_scores: &cutoff_scores,
            x_dropoff_per_context: &x_dropoff_per_context,
            window,
            wordsize: word as i32,
            s_idx: 0,
            s_len: 999,
            failure: &crate::algorithm::tblastx::subjects::XReadFailure::new(),
            passed: None,
            subject_besthit: false,
        };
        // A table that units before filled, every other pair of cases near the limit of its offset;
        // the reference scan of a unit starts on a fresh one.
        let longest = s_frames.iter().map(|f| f.aa_len).max().unwrap_or(0);
        let near_limit = case / 2 % 2 == 1;
        let mut scratch = XScratch::x_used(&pp.groups, longest, window, near_limit, || rng.next());
        for (f, s_frame) in s_frames.iter().enumerate() {
            let offset = if case % 2 == 1 { s_frame.aa_len / 3 } else { 0 };
            let chunk = SubjectChunk {
                offset,
                length: s_frame.aa_len - offset,
                overlap: 0,
                ncbi_length: (s_frame.aa_len - offset) as i32,
                overlap_past_list: false,
            };
            for g in 0..pp.groups.len() {
                if pp.groups[g].lookup.longest_chain <= 0 {
                    continue;
                }
                let unit = pp.x_unit(&inp, f, 0, chunk, g);
                let mut reference: Vec<InitHSP> = Vec::new();
                let mut fresh = XScratch::new(false);
                pp.scan_unit::<_, _, false>(&unit, &inp, &mut fresh, &mut reference, &mut XNoProbe);
                let left = fresh.x_left(chunk.length, window);
                reference.x_sort();
                for sliced in [&pp.sliced.as_ref().unwrap()[g], &filtered[g]] {
                    let mut plain: Vec<Vec<InitHSP>> = Vec::new();
                    // 8..16: the same with LOSAT_X_TBXUNGAPSENT, on the units that take it.
                    let sent = pp.x_unit_sent(&unit, &inp);
                    units += 1;
                    whole_units += usize::from(chunk.offset == 0);
                    sent_units += usize::from(sent);
                    for variant in 0..16 {
                        if variant >= 8 && !sent {
                            continue;
                        }
                        // A stop inside the unit (the scratch's next unit is the one below, whose
                        // table and list are checked).
                        let signal = StopSignal::at_look(1 + case % 2);
                        let set = Some(signal.clone());
                        let failure = XReadFailure::named("TBLASTX", Stop::of(&set));
                        let mut cut: Vec<InitHSP> = Vec::new();
                        scan_sliced_variant::<_, _, 0>(
                            &pp,
                            variant & 7,
                            sliced,
                            &unit,
                            &XSubject {
                                failure: &failure,
                                ..inp
                            },
                            &mut scratch,
                            &mut cut,
                        );
                        assert!(case % 2 == 1 || (signal.is_stopped() && cut.is_empty()));
                        let mut got: Vec<InitHSP> = Vec::new();
                        if variant < 8 {
                            scan_sliced_variant::<_, _, 0>(
                                &pp,
                                variant,
                                sliced,
                                &unit,
                                &inp,
                                &mut scratch,
                                &mut got,
                            );
                        } else if word == 2 {
                            scan_sliced_variant::<_, _, 2>(
                                &pp,
                                variant & 7,
                                sliced,
                                &unit,
                                &inp,
                                &mut scratch,
                                &mut got,
                            );
                        } else {
                            scan_sliced_variant::<_, _, 3>(
                                &pp,
                                variant & 7,
                                sliced,
                                &unit,
                                &inp,
                                &mut scratch,
                                &mut got,
                            );
                        }
                        assert!(
                            scratch.x_left(chunk.length, window) == left,
                            "case {case} frame {f} group {g} variant {variant}: table"
                        );
                        if variant < 4 {
                            plain.push(got.clone());
                        } else {
                            // LOSAT_X_TBXHITBF: the same records in the same order.
                            assert_eq!(
                                got,
                                plain[variant & 3],
                                "case {case} frame {f} group {g} variant {variant}: order"
                            );
                        }
                        got.x_sort();
                        assert_eq!(
                            got, reference,
                            "case {case} frame {f} group {g} variant {variant}: records"
                        );
                    }
                }
                records += reference.len();
                // The compact records, sorted, are today's too.
                let mut compact_ref: Vec<XUnitHsp> = Vec::new();
                pp.scan_unit::<_, _, false>(
                    &unit,
                    &inp,
                    &mut scratch,
                    &mut compact_ref,
                    &mut XNoProbe,
                );
                let mut compact: Vec<XUnitHsp> = Vec::new();
                pp.scan_unit_sliced::<_, true, false>(
                    &pp.sliced.as_ref().unwrap()[g],
                    &unit,
                    &inp,
                    &mut scratch,
                    &mut compact,
                );
                let mut compact_bf: Vec<XUnitHsp> = Vec::new();
                pp.scan_unit_sliced_hits::<_, true, false, true, true, 0>(
                    &pp.sliced.as_ref().unwrap()[g],
                    &unit,
                    &inp,
                    &mut scratch,
                    &mut compact_bf,
                );
                assert_eq!(
                    compact_bf, compact,
                    "case {case} frame {f} group {g}: compact, branch-free"
                );
                compact.x_sort();
                compact_ref.x_sort();
                assert_eq!(
                    compact, compact_ref,
                    "case {case} frame {f} group {g}: compact"
                );
            }
        }
    }
    assert!(cut_groups > 40, "cut groups {cut_groups}");
    assert!(records > 500, "records {records}");
    // The units of a whole frame take the walks when the switch is on, the others (the odd
    // cases' chunks start inside the frame) never.
    assert!(0 < whole_units && whole_units < units);
    assert_eq!(sent_units, if on { whole_units } else { 0 });
}

/// The loops of the unit path that `scan_by` runs; 11: the units of a chunk on one table
/// (`x_scan_in_order`).
const LOOPS: usize = 12;

// No NCBI counterpart: one scan of `unit` on `scratch` by each hit loop, on the masked table where
// `pp.mask_rule` gives one (not the scan in slices, which has none).
fn scan_by(
    pp: &XPairPar,
    form: usize,
    unit: &XUnit,
    inp: &XSubject<'_>,
    scratch: &mut XScratch,
) -> Vec<InitHSP> {
    let mut got: Vec<InitHSP> = Vec::new();
    let sliced = &pp.sliced.as_ref().expect("the slices")[unit.g];
    let no = &mut XNoProbe;
    match form {
        0 => pp.scan_unit_hits::<_, XNoProbe, false, false, false, 0>(
            unit, inp, scratch, &mut got, no,
        ),
        1 => pp
            .scan_unit_hits::<_, XNoProbe, true, false, false, 0>(unit, inp, scratch, &mut got, no),
        2 => pp
            .scan_unit_hits::<_, XNoProbe, false, true, false, 0>(unit, inp, scratch, &mut got, no),
        3 => {
            pp.scan_unit_hits::<_, XNoProbe, true, true, true, 0>(unit, inp, scratch, &mut got, no)
        }
        4 => {
            pp.scan_unit_batched_hits::<_, false, false, false, 0>(unit, inp, scratch, &mut got, 5);
        }
        5 => {
            pp.scan_unit_batched_hits::<_, true, true, true, 0>(
                unit, inp, scratch, &mut got, BATCH,
            );
        }
        6 => scan_sliced_variant::<_, _, 0>(pp, 0, sliced, unit, inp, scratch, &mut got),
        7 => scan_sliced_variant::<_, _, 0>(pp, 2, sliced, unit, inp, scratch, &mut got),
        8 => scan_sliced_variant::<_, _, 0>(pp, 5, sliced, unit, inp, scratch, &mut got),
        9 => scan_sliced_variant::<_, _, 0>(pp, 7, sliced, unit, inp, scratch, &mut got),
        10 if pp.x_unit_sent(unit, inp) => {
            pp.scan_unit_hits::<_, XNoProbe, true, true, true, 3>(unit, inp, scratch, &mut got, no)
        }
        10 => got = scan_by(pp, 3, unit, inp, scratch),
        _ => {
            let units: Vec<XUnit> = (0..pp.groups.len())
                .map(|g| pp.x_unit(inp, unit.f, 0, unit.chunk, g))
                .collect();
            let mut lists: Vec<Vec<InitHSP>> = units.iter().map(|_| Vec::new()).collect();
            pp.x_scan_in_order(&units, inp, scratch, &mut lists);
            got = lists.concat();
        }
    }
    got
}

// No NCBI counterpart: the claim of `XScratch::table`. One scratch kept over a run of random units
// (frame, group, chunk start and length down to less than a word, masked and unmasked tables, every
// hit loop) gives each unit the init HSPs, in their order, and the cells of a fresh scratch; every
// other case starts near the limit of the offset, so that `table` clears the cells on the way.
// Control: a kept table whose offset does not grow gives other lists, so the units do meet the
// cells that others left.
// Then the kept table of a search with a window of 5, whose cells with a flag may hold what is a
// pending mark in the batched scan (x_tbx_extbatch.rs), meets the same unit of a search with the
// window 40 in every loop: `table` clears it.
#[test]
fn a_kept_scratch_gives_the_init_hsps_of_a_fresh_one() {
    let alphabets = [aa("ACDEKLMNPQRSTVWY"), aa("AKLE"), aa("ACW")];
    let params = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let serial = crate::utils::threading::SearchPool::x_serial(crate::utils::stop::Stop::NONE);
    let mut rng = Rng(0x6b65_7074_7ab1_e001);
    let (mut saved, mut masked_units, mut control_differs) = (0usize, 0usize, 0usize);
    let mut marks_left = 0usize;
    let mut by_form = [0usize; LOOPS];
    for case in 0..6 {
        let abc = &alphabets[case % 3];
        let frames: Vec<QueryFrame> = [1i8, 2, 3, -1, -2, -3]
            .iter()
            .map(|&f| {
                let len = 20 + rng.below(140) as usize;
                frame(f, &residues(&mut rng, len, abc, &[]))
            })
            .collect();
        let source: Vec<u8> = frames
            .iter()
            .flat_map(|f| f.aa_seq[1..f.aa_len + 1].to_vec())
            .collect();
        let s_frames: Vec<OwnedFrame> = [1i8, 2, 3, -1, -2, -3]
            .iter()
            .map(|&f| {
                let len = 100 + rng.below(600) as usize;
                frame(f, &residues(&mut rng, len, abc, &source))
            })
            .collect();
        let queries = [frames];
        let (lookup, contexts) = build_ncbi_lookup(&queries, 11, &params, true);
        let starts = group_starts(&contexts, X_MAX_GROUPS);
        let spans = x_group_spans(&contexts, &starts);
        let parts = x_partition(&spans, 50, 0)
            .unwrap_or_else(|| spans.iter().map(|&(a, _)| vec![a]).collect());
        let q = XPairLutQuery::x_prepare_for(&queries, 11, true, ScoringMatrix::Blosum62, 3)
            .expect("direct builder");
        let sliced = lut_direct_sliced(&q, &starts, &parts, &serial, false).expect("groups");
        let cutoff_scores: Vec<i32> = (0..contexts.len())
            .map(|i| 10 + (i as i32 % 4) * 3)
            .collect();
        let x_dropoff_per_context: Vec<i32> = (0..contexts.len())
            .map(|i| [7, 16, 30, 200][i % 4])
            .collect();
        let mut pp = XPairPar {
            groups: build_groups(&lookup, &contexts, X_MAX_GROUPS),
            stub: false,
            sent: x_tbx_sent_contexts(contexts.iter().map(|c| c.aa_seq.as_slice())),
            sc: Blosum62Score,
            sliced: Some(sliced),
            mask_rule: None,
            extents: x_group_extents(&contexts, X_MAX_GROUPS),
            ctx_of: x_ctx_table(&lookup, true),
        };
        let window = [40, 3 + BATCH as i32, 64][case / 2];
        let inp = XSubject {
            s_frames_preliminary: &s_frames,
            s_frames: &s_frames,
            contexts: &contexts,
            cutoff_scores: &cutoff_scores,
            x_dropoff_per_context: &x_dropoff_per_context,
            window,
            wordsize: 3,
            s_idx: 0,
            s_len: 999,
            failure: &crate::algorithm::tblastx::subjects::XReadFailure::new(),
            passed: None,
            subject_besthit: false,
        };
        let near_limit = case % 2 == 1;
        // `x_scan_in_order`'s table covers every group: the used table is wider than any unit's.
        let longest = 700 + source.len();
        let mut kept = XScratch::x_used(&pp.groups, longest, window, near_limit, || rng.next());
        let mut not_grown = XScratch::new(false);
        let mut resets = 0usize;
        for step in 0..120 {
            let g = rng.below(pp.groups.len() as u64) as usize;
            if pp.groups[g].lookup.longest_chain <= 0 {
                continue;
            }
            let f = rng.below(6) as usize;
            let whole = s_frames[f].aa_len;
            let (offset, length) = match rng.below(4) {
                0 => (0, whole),
                1 => (rng.below(20) as usize, rng.below(8) as usize),
                _ => {
                    let offset = rng.below(whole as u64) as usize;
                    (offset, 1 + rng.below((whole - offset) as u64) as usize)
                }
            };
            let chunk = SubjectChunk {
                offset,
                length,
                overlap: 0,
                ncbi_length: length as i32,
                overlap_past_list: false,
            };
            pp.mask_rule = (rng.below(2) == 0).then_some(XMaskRule {
                max_cells: usize::MAX,
                ratio: 1,
                band_cells: None,
            });
            let unit = pp.x_unit(&inp, f, 0, chunk, g);
            masked_units += usize::from(pp.x_unit_mask(&unit, window).is_some());
            let form = rng.below(LOOPS as u64) as usize;
            let mut fresh = XScratch::new(false);
            let want = scan_by(&pp, form, &unit, &inp, &mut fresh);
            let before = kept.next_offset;
            let got = scan_by(&pp, form, &unit, &inp, &mut kept);
            resets += usize::from(kept.next_offset < before);
            assert_eq!(got, want, "case {case} step {step} form {form}: records");
            if length >= 3 {
                assert_eq!(
                    kept.x_left(length, window),
                    fresh.x_left(length, window),
                    "case {case} step {step} form {form}: table"
                );
            } else {
                assert_eq!(kept.next_offset, before, "a chunk without a word");
            }
            saved += want.len();
            by_form[form] += want.len();
            not_grown.next_offset = window;
            let stale = scan_by(&pp, 0, &unit, &inp, &mut not_grown);
            let plain = scan_by(&pp, 0, &unit, &inp, &mut XScratch::new(false));
            control_differs += usize::from(stale != plain);
        }
        // A thread's next search has another window: a unit after the first unit of a table of a
        // search with a window of 5.
        let of_unit = |i: usize| (i / 6, i % 6);
        for (g, f) in (0..6 * pp.groups.len()).map(of_unit) {
            if pp.groups[g].lookup.longest_chain <= 0 {
                continue;
            }
            let chunk = SubjectChunk {
                offset: 0,
                length: s_frames[f].aa_len,
                overlap: 0,
                ncbi_length: s_frames[f].aa_len as i32,
                overlap_past_list: false,
            };
            pp.mask_rule = None;
            for form in 0..LOOPS {
                let small = XSubject { window: 5, ..inp };
                let default = XSubject { window: 40, ..inp };
                let mut kept = XScratch::new(false);
                kept.table(longest + source.len(), 0, 5, false);
                kept.next_offset = 5;
                scan_by(
                    &pp,
                    0,
                    &pp.x_unit(&small, f, 0, chunk, g),
                    &small,
                    &mut kept,
                );
                marks_left += (kept.diag.iter())
                    .filter(|cell| cell.flag() != 0 && cell.last_hit() < BATCH as i32)
                    .count();
                let unit = pp.x_unit(&default, f, 0, chunk, g);
                let got = scan_by(&pp, form, &unit, &default, &mut kept);
                let mut fresh = XScratch::new(false);
                let want = scan_by(&pp, form, &unit, &default, &mut fresh);
                assert_eq!(got, want, "case {case} group {g} frame {f} form {form}");
                let length = chunk.length;
                assert_eq!(kept.x_left(length, 40), fresh.x_left(length, 40));
            }
        }
        // Cleared on the way in the cases near the limit only.
        assert_eq!(resets > 0, near_limit, "case {case}: {resets} resets");
        assert!(resets <= 1 && kept.next_offset < i32::MAX / 8);
    }
    assert!(saved > 1_000, "saved {saved}");
    assert!(by_form.iter().all(|&n| n > 0), "saved by loop {by_form:?}");
    assert!(masked_units > 50, "masked units {masked_units}");
    assert!(marks_left > 0, "no cell that reads as a pending mark");
    assert!(control_differs > 10, "control differs {control_differs}");
}

// No NCBI counterpart: a scratch outlives a search that its caller stopped (`X_POOL_SCRATCH`). A
// scan of a long unit stopped at its second look, after pairs that wrote cells, leaves no pending
// mark of the batched extensions (x_tbx_extbatch.rs), and the same unit then gives the init HSPs
// and the cells of a fresh scratch, for every hit loop.
#[test]
fn a_scan_stopped_after_its_first_pairs_leaves_a_usable_scratch() {
    let abc = aa("AKLE");
    let params = lookup_protein_params_ungapped(ScoringMatrix::Blosum62);
    let serial = crate::utils::threading::SearchPool::x_serial(Stop::NONE);
    let mut rng = Rng(0x5709_7ab1_e002);
    let query = residues(&mut rng, 300, &abc, &[]);
    let s_frames: Vec<OwnedFrame> = vec![frame(1, &residues(&mut rng, 4000, &abc, &query))];
    let queries = [vec![frame(1, &query)]];
    let (lookup, contexts) = build_ncbi_lookup(&queries, 11, &params, true);
    let starts = group_starts(&contexts, X_MAX_GROUPS);
    let parts = x_partition(&x_group_spans(&contexts, &starts), 50, 0).expect("slices");
    let q = XPairLutQuery::x_prepare_for(&queries, 11, true, ScoringMatrix::Blosum62, 3)
        .expect("direct builder");
    let pp = XPairPar {
        groups: build_groups(&lookup, &contexts, X_MAX_GROUPS),
        stub: false,
        sent: x_tbx_sent_contexts(contexts.iter().map(|c| c.aa_seq.as_slice())),
        sc: Blosum62Score,
        sliced: Some(lut_direct_sliced(&q, &starts, &parts, &serial, false).expect("groups")),
        mask_rule: None,
        extents: x_group_extents(&contexts, X_MAX_GROUPS),
        ctx_of: x_ctx_table(&lookup, true),
    };
    let window = 40;
    let inp = XSubject {
        s_frames_preliminary: &s_frames,
        s_frames: &s_frames,
        contexts: &contexts,
        cutoff_scores: &vec![10; contexts.len()],
        x_dropoff_per_context: &vec![16; contexts.len()],
        window,
        wordsize: 3,
        s_idx: 0,
        s_len: 12_002,
        failure: &XReadFailure::new(),
        passed: None,
        subject_besthit: false,
    };
    let length = s_frames[0].aa_len;
    let chunk = SubjectChunk {
        offset: 0,
        length,
        overlap: 0,
        ncbi_length: length as i32,
        overlap_past_list: false,
    };
    let g = (0..pp.groups.len())
        .find(|&g| pp.groups[g].lookup.longest_chain > 0)
        .expect("a group with words");
    let unit = pp.x_unit(&inp, 0, 0, chunk, g);
    let mut kept = XScratch::new(false);
    for form in 0..LOOPS {
        let signal = Some(StopSignal::at_look(2));
        let failure = XReadFailure::named("TBLASTX", Stop::of(&signal));
        let stopped = XSubject {
            failure: &failure,
            ..inp
        };
        let cut = scan_by(&pp, form, &unit, &stopped, &mut kept);
        let mut fresh = XScratch::new(false);
        let want = scan_by(&pp, form, &unit, &inp, &mut fresh);
        assert!(
            !cut.is_empty() && cut.len() < want.len(),
            "form {form}: {} of {} init HSPs before the stop",
            cut.len(),
            want.len()
        );
        assert!(
            (kept.diag.iter()).all(|cell| cell.flag() == 0 || cell.last_hit() >= BATCH as i32),
            "form {form}: a pending mark is left"
        );
        let got = scan_by(&pp, form, &unit, &inp, &mut kept);
        assert_eq!(got, want, "form {form}: records");
        assert_eq!(
            kept.x_left(length, window),
            fresh.x_left(length, window),
            "form {form}: table"
        );
    }
}
