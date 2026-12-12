//! Search multiple PSSMs against the same decoded subject. Only the word lookup is
//! shared. Filtering, the two-hit test, extension, scoring and ranking still run in
//! each profile's own coordinates, with its own statistics and diagonal table.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-99
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-603
//! Project the joined stream onto one profile. A word contributes precisely that
//! profile's original chain, in order, and the words occur at increasing subject
//! positions. Each extension updates its own diagonal before the next hit. Thus
//! every profile observes the same events and state as in an independent scan.

use super::{
    x_test_hit, BlastAaLookupTable, BlastpHspList, DiagStruct, EvenGapLinkParams, EvalueStats,
    JoinedPssmScratch, KarlinParams, LinkContext, PssmPrelim, PssmRows, PssmSubjectScratch,
    WindowPastPssm, XPrelimHsp, BLASTAA_SIZE,
};
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::stats::BlastGumbelBlk;

/// An owned snapshot for transfer from an independent round to its scan worker.
/// Preserve the finalized chains (including masks) and all floating-point values.
/// The single-profile acceleration index would duplicate the joined one.
pub(crate) struct OwnedPssmPrelim {
    rows: QueryPssm,
    lookup: BlastAaLookupTable,
    word_size: i32,
    window: i32,
    x_dropoff: i32,
    word_cutoff: i32,
    hit_cutoff: i32,
    gap_open: i32,
    gap_extend: i32,
    x_drop_gapped: i32,
    karlin: KarlinParams,
    gumbel: Option<BlastGumbelBlk>,
    search_space: i64,
    prelim_evalue: f64,
    link: Option<(EvenGapLinkParams, LinkContext)>,
    subject_besthit: bool,
}

impl OwnedPssmPrelim {
    pub(crate) fn new(profile: &PssmPrelim<'_, QueryPssm>) -> Self {
        let table = profile.lookup;
        Self {
            rows: (*profile.rows).clone(),
            lookup: BlastAaLookupTable {
                backbone: table.backbone.to_vec().into(),
                overflow: table.overflow.to_vec().into(),
                pv: table.pv.clone(),
                frame_bases: table.frame_bases.clone(),
                num_contexts: table.num_contexts,
                query_length: table.query_length,
                word_length: table.word_length,
                alphabet_size: table.alphabet_size,
                charsize: table.charsize,
                mask: table.mask,
                longest_chain: table.longest_chain,
                threshold: table.threshold,
                row_max: table.row_max.clone(),
            },
            word_size: profile.word_size,
            window: profile.window,
            x_dropoff: profile.x_dropoff,
            word_cutoff: profile.word_cutoff,
            hit_cutoff: profile.hit_cutoff,
            gap_open: profile.gap_open,
            gap_extend: profile.gap_extend,
            x_drop_gapped: profile.x_drop_gapped,
            karlin: *profile.karlin,
            gumbel: profile.stats.gumbel.copied(),
            search_space: profile.stats.search_space,
            prelim_evalue: profile.prelim_evalue,
            link: profile.link,
            subject_besthit: profile.subject_besthit,
        }
    }

    pub(crate) fn window(&self) -> i32 {
        self.window
    }

    pub(crate) fn borrowed(&self) -> PssmPrelim<'_, QueryPssm> {
        PssmPrelim {
            rows: &self.rows,
            triplets: None,
            lookup: &self.lookup,
            word_size: self.word_size,
            window: self.window(),
            x_dropoff: self.x_dropoff,
            word_cutoff: self.word_cutoff,
            hit_cutoff: self.hit_cutoff,
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            x_drop_gapped: self.x_drop_gapped,
            karlin: &self.karlin,
            stats: EvalueStats::new(self.gumbel.as_ref(), self.search_space),
            prelim_evalue: self.prelim_evalue,
            link: self.link,
            subject_besthit: self.subject_besthit,
        }
    }
}

const KEYS: usize = 1 << 15;
const ESCAPE: u16 = 0x0fff;
const BLOCK: usize = 16;

/// Immutable index shared by all workers of a group of two to four profiles.
/// Each word's descriptor holds the start of a contiguous run and its length
/// (four low bits). Each posting is a query offset in ten bits and a profile
/// number in two bits. The upper four bits are filled at scan time with the
/// subject position within a block. Long runs and offsets too large for this
/// representation use one escape posting, expanded from the original tables.
pub(crate) struct JoinedPssm<'a, R: PssmRows> {
    profiles: &'a [PssmPrelim<'a, R>],
    words: Box<[u32; KEYS]>,
    postings: Vec<u16>,
    starts: [usize; 5],
    masks: [i32; 4],
    windows: [i32; 4],
    uniform: bool,
}

impl<'a, R: PssmRows> JoinedPssm<'a, R> {
    /// None leaves the group to the ordinary single-profile entry points.
    pub(crate) fn new(profiles: &'a [PssmPrelim<'a, R>], diag_masks: &[i32]) -> Option<Self> {
        let width = profiles.len();
        if !(2..=4).contains(&width) || diag_masks.len() != width {
            return None;
        }
        let mut starts = [0usize; 5];
        let mut masks = [0i32; 4];
        let mut windows = [0i32; 4];
        let size = profiles[0].lookup.backbone.len();
        for (lane, profile) in profiles.iter().enumerate() {
            let lookup = profile.lookup;
            let mask = diag_masks[lane];
            if profile.word_size != 3
                || profile.window == 0
                || lookup.word_length != 3
                || lookup.charsize != 5
                || lookup.mask != 0x7fff
                || lookup.backbone.len() != size
                || size > KEYS
                || mask < 0
            {
                return None;
            }
            starts[lane + 1] = starts[lane].checked_add(mask as usize + 1)?;
            masks[lane] = mask;
            windows[lane] = profile.window;
        }
        let uniform = (1..width).all(|i| masks[i] == masks[0] && windows[i] == windows[0]);

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
        // Flatten the already finalized PSSM cells. A descriptor represents at
        // most 15 entries, so the start is at most 15 * KEYS and fits 28 bits.
        let mut words = vec![0u32; KEYS];
        let mut postings = Vec::with_capacity(size * 2);
        for (key, descriptor) in words.iter_mut().take(size).enumerate() {
            let start = postings.len();
            'profiles: for (lane, profile) in profiles.iter().enumerate() {
                let hits = profile.lookup.get_hits(key);
                if hits.len() + (postings.len() - start) >= BLOCK {
                    postings.truncate(start);
                    postings.push(ESCAPE);
                    break;
                }
                for &q in hits {
                    if !(0..1023).contains(&q) {
                        postings.truncate(start);
                        postings.push(ESCAPE);
                        break 'profiles;
                    }
                    postings.push(((q as u16) << 2) | lane as u16);
                }
            }
            *descriptor = ((start as u32) << 4) | (postings.len() - start) as u32;
        }
        // The scan can copy a full block at any start, including the final
        // empty cell. Only the first count entries of each copy are retained.
        postings.extend_from_slice(&[0; BLOCK]);
        Some(Self {
            profiles,
            words: words.into_boxed_slice().try_into().ok()?,
            postings,
            starts,
            masks,
            windows,
            uniform,
        })
    }

    pub(crate) fn scratch(&self) -> JoinedPssmScratch {
        let width = self.profiles.len();
        JoinedPssmScratch {
            subjects: (0..width).map(|_| PssmSubjectScratch::new()).collect(),
            diagonals: vec![DiagStruct::default(); self.starts[width]],
            offsets: self.windows,
        }
    }

    /// Start an independent block at each profile's initial offset.
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-146
    pub(crate) fn reset(&self, scratch: &mut JoinedPssmScratch) {
        scratch.diagonals.fill(DiagStruct::default());
        scratch.offsets = self.windows;
    }

    /// Use the database's single-thread offset for a block of a common-window
    /// run. With different windows each cleared ring starts at its own window.
    pub(crate) fn reset_for_block(&self, scratch: &mut JoinedPssmScratch, first_diag_offset: i32) {
        self.reset(scratch);
        if self.windows[..self.profiles.len()]
            .iter()
            .all(|&window| window == self.windows[0])
        {
            scratch.offsets.fill(first_diag_offset);
        }
    }

    /// Emit one subject result per lane in profile order, even when a preceding
    /// profile reports a gapped window error. No result or scratch is shared.
    pub(crate) fn search_subject(
        &self,
        scratch: &mut JoinedPssmScratch,
        s_idx: u32,
        aa_seq: &[u8],
        aa_len: usize,
        mut emit: impl FnMut(usize, Result<Option<BlastpHspList<XPrelimHsp>>, WindowPastPssm>),
    ) {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1429-1432
        if aa_len == 0 {
            for lane in 0..self.profiles.len() {
                emit(lane, Ok(None));
            }
            return;
        }
        let joined = (3..=i32::MAX as usize).contains(&aa_len);
        if joined {
            for state in &mut scratch.subjects {
                state.init_hsps.clear();
            }
            if self.uniform {
                self.find_words::<true>(scratch, aa_seq, aa_len);
            } else {
                self.find_words::<false>(scratch, aa_seq, aa_len);
            }
        }
        for (lane, profile) in self.profiles.iter().enumerate() {
            let state = &mut scratch.subjects[lane];
            let range = self.starts[lane]..self.starts[lane + 1];
            let offset = &mut scratch.offsets[lane];
            let result = if joined {
                profile.finish_subject(state, s_idx, &aa_seq[1..], aa_len)
            } else {
                // Single-position, zero-padded scan of a subject shorter than
                // the word. Two-hit searches never read the offset-pair buffer.
                profile.search_subject(
                    state,
                    &mut [],
                    &mut scratch.diagonals[range.clone()],
                    self.masks[lane],
                    *offset,
                    s_idx,
                    aa_seq,
                    aa_len,
                )
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
            if *offset >= i32::MAX / 4 {
                *offset = profile.window;
                scratch.diagonals[range].fill(DiagStruct::clear(profile.window));
            } else {
                *offset += aa_len as i32 + profile.window;
            }
            emit(lane, result);
        }
    }

    /// For equal windows and masks all offsets advance together. Specialize that
    /// arithmetic without changing the separate table slices or score cutoffs.
    #[inline]
    fn find_words<const UNIFORM: bool>(
        &self,
        scratch: &mut JoinedPssmScratch,
        aa_seq: &[u8],
        aa_len: usize,
    ) {
        let raw = &aa_seq[1..aa_seq.len() - 1];
        let offsets = scratch.offsets;
        let masks = self.masks;
        let windows = self.windows;
        let starts = self.starts;
        self.scan(&aa_seq[1..=aa_len], |lane, q, s| {
            let (base, mask, offset, window) = if UNIFORM {
                let mask = masks[0];
                (lane * (mask as usize + 1), mask, offsets[0], windows[0])
            } else {
                (starts[lane], masks[lane], offsets[lane], windows[lane])
            };
            let coord = (q.wrapping_sub(s) & mask) as usize;
            let entry = &mut scratch.diagonals[base + coord];
            if let Some((last, diff)) = x_test_hit(entry, s, offset, window, 3) {
                self.profiles[lane].extend_candidate(
                    &mut scratch.subjects[lane].init_hsps,
                    raw,
                    offset,
                    q,
                    s,
                    last,
                    diff,
                    entry,
                );
            }
        });
    }

    /// Decode one stream of subject words. A fixed-width append avoids a
    /// count-dependent copy loop. Before position i there are at most 15*i
    /// retained postings, so all 16 writes lie inside the block buffer.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-99
    #[inline(always)]
    fn scan(&self, subject: &[u8], mut hit: impl FnMut(usize, i32, i32)) {
        let largest = subject.iter().copied().max().unwrap_or(0);
        assert!(
            usize::from(largest) < BLASTAA_SIZE,
            "letter {largest} outside the lookup table's alphabet"
        );
        let mut key = (usize::from(subject[0]) << 5) | usize::from(subject[1]);
        let mut events = [0u16; BLOCK * BLOCK];
        for (block, letters) in subject[2..].chunks(BLOCK).enumerate() {
            let mut used = 0usize;
            for (position, &letter) in letters.iter().enumerate() {
                key = ((key << 5) | usize::from(letter)) & 0x7fff;
                let desc = self.words[key] as usize;
                let start = desc >> 4;
                let src = &self.postings[start..start + BLOCK];
                let dst = &mut events[used..used + BLOCK];
                let stamp = (position as u16) << 12;
                for i in 0..BLOCK {
                    dst[i] = src[i] | stamp;
                }
                used += desc & 15;
            }
            for &event in &events[..used] {
                let s = block * BLOCK + usize::from(event >> 12);
                let tag = event & 0x0fff;
                if tag == ESCAPE {
                    self.replay(subject, s, &mut hit);
                } else {
                    hit(usize::from(tag & 3), i32::from(tag >> 2), s as i32);
                }
            }
        }
    }

    /// No truncation: replay the complete chain of every profile at this word.
    #[inline(never)]
    fn replay(&self, subject: &[u8], s: usize, hit: &mut impl FnMut(usize, i32, i32)) {
        let key = (usize::from(subject[s]) << 10)
            | (usize::from(subject[s + 1]) << 5)
            | usize::from(subject[s + 2]);
        for (lane, profile) in self.profiles.iter().enumerate() {
            for &q in profile.lookup.get_hits(key) {
                hit(lane, q, s as i32);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::pssm_search::lookup::build_pssm_lookup;

    fn profile<'a>(
        rows: &'a QueryPssm,
        table: &'a BlastAaLookupTable,
        karlin: &'a KarlinParams,
        window: i32,
    ) -> PssmPrelim<'a, QueryPssm> {
        PssmPrelim {
            rows,
            triplets: None,
            lookup: table,
            word_size: 3,
            window,
            x_dropoff: 12,
            word_cutoff: 16,
            hit_cutoff: 22,
            gap_open: 11,
            gap_extend: 1,
            x_drop_gapped: 25,
            karlin,
            stats: EvalueStats::new(None, 10_000),
            prelim_evalue: 1.0,
            link: None,
            subject_besthit: false,
        }
    }

    fn rows_of(letters: &[u8]) -> QueryPssm {
        QueryPssm::new(
            letters
                .iter()
                .map(|&letter| {
                    let mut row = [-5; BLASTAA_SIZE];
                    row[usize::from(letter)] = 6;
                    row
                })
                .collect(),
        )
    }

    #[test]
    fn joined_pssm_keeps_every_posting_at_block_and_overflow_boundaries() {
        // The first word has 15 hits, the second 16. The last word of
        // profile 3 starts at 1023, beyond the compact offsets.
        let rows: Vec<_> = [(8, 8), (6, 6), (5, 6), (4, 4)]
            .into_iter()
            .enumerate()
            .map(|(lane, (a, b))| {
                let mut sequence = vec![1; a];
                sequence.extend(vec![2; b]);
                if lane == 3 {
                    sequence.resize(1023, 3);
                    sequence.extend([27, 27, 27]);
                }
                rows_of(&sequence)
            })
            .collect();
        let tables: Vec<_> = rows.iter().map(|r| build_pssm_lookup(r, 3, 18)).collect();
        let karlin = KarlinParams::default();
        let profiles: Vec<_> = rows
            .iter()
            .zip(&tables)
            .map(|(r, t)| profile(r, t, &karlin, 40))
            .collect();
        let mut subject = vec![1; 35];
        subject.extend([2; 35]);
        subject.extend([27; 35]);
        // Exhaust the complete NCBIstdaa three-letter alphabet, empty
        // words included. The transitions also supply mixed-length lists.
        for a in 0..28 {
            for b in 0..28 {
                for c in 0..28 {
                    subject.extend([a, b, c]);
                }
            }
        }
        for width in 2..=4 {
            let masks = [63, 63, 63, 2047];
            let group = JoinedPssm::new(&profiles[..width], &masks[..width]).unwrap();
            let mut actual = Vec::new();
            group.scan(&subject, |lane, q, s| actual.push((lane, q, s)));
            let mut expected = Vec::new();
            for (s, word) in subject.windows(3).enumerate() {
                let key = (usize::from(word[0]) << 10)
                    | (usize::from(word[1]) << 5)
                    | usize::from(word[2]);
                for (lane, table) in tables[..width].iter().enumerate() {
                    for &q in table.get_hits(key) {
                        expected.push((lane, q, s as i32));
                    }
                }
            }
            assert_eq!(actual, expected);
            if width == 4 {
                assert_eq!(group.words[1057] & 15, 15);
                assert!(actual.iter().any(|&(lane, q, _)| lane == 3 && q == 1023));
            }
        }
    }

    // Compare every coordinate, frame, raw score and E-value bit pattern.
    fn compare_lists(
        actual: &Result<Option<BlastpHspList<XPrelimHsp>>, WindowPastPssm>,
        expected: &Result<Option<BlastpHspList<XPrelimHsp>>, WindowPastPssm>,
    ) {
        match (actual, expected) {
            (Ok(None), Ok(None)) => {}
            (Err(a), Err(b)) => assert_eq!(a, b),
            (Ok(Some(a)), Ok(Some(b))) => {
                assert_eq!(a.oid, b.oid);
                assert_eq!(a.query_index, b.query_index);
                assert_eq!(a.best_evalue.to_bits(), b.best_evalue.to_bits());
                let fields = |item: &XPrelimHsp| {
                    let h = item.hsp;
                    (
                        [
                            h.query_start,
                            h.query_end,
                            h.subject_start,
                            h.subject_end,
                            h.gapped_query_start,
                            h.gapped_subject_start,
                            h.raw_score,
                            h.query_context,
                            h.query_frame,
                            h.subject_frame,
                        ],
                        h.query_length,
                        h.q_idx,
                        h.s_idx,
                        item.e_value.to_bits(),
                    )
                };
                assert!(a.hsps.iter().map(fields).eq(b.hsps.iter().map(fields)));
            }
            _ => panic!("joined result {actual:?}, expected {expected:?}"),
        }
    }

    #[test]
    fn joined_pssm_matches_independent_profiles_and_diagonal_resets() {
        fn transferable<T: Send + Sync>() {}
        transferable::<OwnedPssmPrelim>();
        let karlin = KarlinParams::default();
        let sequences: Vec<Vec<u8>> = [35, 61, 80, 96]
            .into_iter()
            .enumerate()
            .map(|(lane, len)| {
                (0..len)
                    .map(|i| (1 + (i * 7 + i / 11 + lane) % 20) as u8)
                    .collect()
            })
            .collect();
        let rows: Vec<_> = sequences.iter().map(|s| rows_of(s)).collect();
        let tables: Vec<_> = rows.iter().map(|r| build_pssm_lookup(r, 3, 18)).collect();
        let mut subjects = vec![vec![], vec![1], vec![1, 8], vec![1, 8, 15], vec![27; 65]];
        subjects.extend(sequences);
        for uniform in [false, true] {
            let masks = if uniform { [255; 4] } else { [63, 127, 127, 255] };
            let windows = if uniform { [40; 4] } else { [20, 32, 40, 48] };
            let profiles: Vec<_> = (0..4)
                .map(|lane| {
                    let mut p = profile(&rows[lane], &tables[lane], &karlin, windows[lane]);
                    p.subject_besthit = lane % 2 == 0;
                    p.x_dropoff = 4 * lane as i32;
                    p.word_cutoff += lane as i32;
                    p.stats.search_space += lane as i64;
                    p
                })
                .collect();
            let owned: Vec<_> = profiles.iter().map(OwnedPssmPrelim::new).collect();
            let views: Vec<_> = owned.iter().map(OwnedPssmPrelim::borrowed).collect();
            let batch = JoinedPssm::new(&views, &masks).unwrap();
            let mut scratch = batch.scratch();
            let mut scalar: Vec<_> = (0..4).map(|_| PssmSubjectScratch::new()).collect();
            let mut diagonals: Vec<_> = masks
                .iter()
                .map(|&m| vec![DiagStruct::default(); m as usize + 1])
                .collect();
            // Cross the reset threshold partway through the common-window run.
            let first = i32::MAX / 4 - 150;
            batch.reset_for_block(&mut scratch, first);
            let mut offsets = if uniform { [first; 4] } else { windows };
            let mut found = [false; 4];
            for (oid, letters) in subjects.iter().enumerate() {
                let len = letters.len();
                let mut seq = vec![0];
                seq.extend_from_slice(letters);
                seq.push(0);
                let mut actual = Vec::new();
                batch.search_subject(&mut scratch, oid as u32, &seq, len, |lane, result| {
                    assert_eq!(lane, actual.len());
                    actual.push(result);
                });
                assert_eq!(actual.len(), 4);
                for (lane, p) in profiles.iter().enumerate() {
                    let expected = if len == 0 {
                        Ok(None)
                    } else {
                        let result = p.search_subject(
                            &mut scalar[lane],
                            &mut [],
                            &mut diagonals[lane],
                            masks[lane],
                            offsets[lane],
                            oid as u32,
                            &seq,
                            len,
                        );
                        if offsets[lane] >= i32::MAX / 4 {
                            offsets[lane] = windows[lane];
                            diagonals[lane].fill(DiagStruct::clear(windows[lane]));
                        } else {
                            offsets[lane] += len as i32 + windows[lane];
                        }
                        result
                    };
                    compare_lists(&actual[lane], &expected);
                    found[lane] |= matches!(expected, Ok(Some(_)));
                    assert_eq!(scratch.offsets[lane], offsets[lane]);
                    let slice = batch.starts[lane]..batch.starts[lane + 1];
                    assert_eq!(&scratch.diagonals[slice], diagonals[lane].as_slice());
                }
            }
            assert!(found.iter().all(|&hit| hit));
            batch.reset(&mut scratch);
            assert_eq!(scratch.offsets, windows);
            assert!(scratch.diagonals.iter().all(|d| *d == DiagStruct::default()));
        }
    }

    #[test]
    fn joined_pssm_rejects_incompatible_scan_shapes() {
        let rows = rows_of(&[1, 2, 3, 4]);
        let table = build_pssm_lookup(&rows, 3, 18);
        let karlin = KarlinParams::default();
        let mut profiles: Vec<_> = (0..5).map(|_| profile(&rows, &table, &karlin, 40)).collect();
        assert!(JoinedPssm::new(&profiles[..1], &[63]).is_none());
        assert!(JoinedPssm::new(&profiles, &[63; 5]).is_none());
        assert!(JoinedPssm::new(&profiles[..2], &[63]).is_none());
        profiles[0].window = 0;
        assert!(JoinedPssm::new(&profiles[..2], &[63, 63]).is_none());
        profiles[0].window = 40;
        profiles[1].word_size = 2;
        assert!(JoinedPssm::new(&profiles[..2], &[63, 63]).is_none());
    }
}
