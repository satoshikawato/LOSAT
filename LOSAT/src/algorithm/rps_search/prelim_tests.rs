use super::*;
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::core::subject_split::MAX_DBSEQ_LEN;

fn prelim_list(oid: u32, score: i32, e_value: f64) -> BlastpHspList<XPrelimHsp> {
    BlastpHspList {
        oid,
        query_index: 0,
        hsps: vec![XPrelimHsp {
            hsp: BlastpPreliminaryHsp {
                query_start: 0,
                query_end: 10,
                subject_start: 0,
                subject_end: 10,
                gapped_query_start: 0,
                gapped_subject_start: 0,
                raw_score: score,
                query_context: 0,
                query_frame: 0,
                subject_frame: 0,
                query_length: 100,
                q_idx: 0,
                s_idx: oid,
            },
            e_value,
        }],
        best_evalue: f64::MAX,
    }
}

// blast_engine.c:874-899, blast_hits.c (`Blast_HitListUpdate`, `s_EvalueCompareHSPLists`):
// without the Gumbel block every preliminary HSP has the e-value 0, so the lists are ordered
// by the first HSP's score (down), then the ordinal id (down), which is the order of
// rpsblast's composition-based redo's reads: the last list read is the lowest, and its
// profile's K is the batch's (`stream_lists`, `RpsTraceback::trace_query_redo`).
#[test]
fn lists_of_e_value_zero_are_ordered_by_score_then_ordinal_id() {
    let mut hit_list = BlastpHitList::new(10);
    for (oid, score) in [(0, 50), (1, 80), (2, 80), (3, 65)] {
        hit_list.update(prelim_list(oid, score, 0.0));
    }
    hit_list.sort_by_evalue();
    let oids: Vec<u32> = hit_list.hsplist_array[..hit_list.hsplist_count]
        .iter()
        .map(|list| list.oid)
        .collect();
    assert_eq!(oids, vec![2, 1, 3, 0]);
    // With e-values the best e-value decides first.
    let mut hit_list = BlastpHitList::new(10);
    for (oid, score, e_value) in [(0, 50, 1e-5), (1, 80, 1e-2), (2, 80, 1e-9)] {
        hit_list.update(prelim_list(oid, score, e_value));
    }
    hit_list.sort_by_evalue();
    let oids: Vec<u32> = hit_list.hsplist_array[..hit_list.hsplist_count]
        .iter()
        .map(|list| list.oid)
        .collect();
    assert_eq!(oids, vec![2, 0, 1]);
}

fn kept_oids(lists: &[(u32, i32, f64)]) -> Vec<u32> {
    let size = crate::algorithm::blastn::hsp::get_prelim_hitlist_size(1, false, true);
    assert_eq!(size, 10);
    let mut hit_list = BlastpHitList::new(size);
    for &(oid, score, e_value) in lists {
        hit_list.update(prelim_list(oid, score, e_value));
    }
    hit_list.sort_by_evalue();
    hit_list.hsplist_array[..hit_list.hsplist_count]
        .iter()
        .map(|list| list.oid)
        .collect()
}

// The prelim hit list holds `min(max(2*size, 10), size + 50)` lists, 10 for `-max_target_seqs`
// 1 to 5 (blast_hits.c:68), and a list past that capacity goes through
// `Blast_HitListUpdate` (blast_hits.c:3243-3297) into the heap whose root is the worst list:
// with `s_EvalueCompareHSPLists` (blast_hits.c:3078-3106) ordering by best E-value (up), then
// the first HSP's score (down), then `BLAST_CMP` of `h2->oid` against `h1->oid`, in that order: of
// two lists equal in E-value and score the one of the higher ordinal id is the better, so the root
// is the lowest id of the worst tie and a new list of a higher id replaces it ("newer hits with
// score and e-value both equal to the current worst will be saved"), one of a lower id is
// discarded. The kept lists are therefore the best 10 of the total order whatever the insertion
// order, and sorted they read best first.
#[test]
fn a_full_prelim_list_of_equal_e_values_keeps_the_best_ten_of_the_total_order() {
    let ascending: Vec<u32> = (0..18).collect();
    let descending: Vec<u32> = (0..18).rev().collect();
    let shuffled = [
        9u32, 3, 17, 0, 12, 5, 16, 1, 8, 14, 2, 11, 6, 15, 4, 13, 7, 10,
    ];
    for order in [ascending.as_slice(), descending.as_slice(), &shuffled] {
        // Equal e-value 0 and equal score: the ten highest ordinal ids, highest first.
        let equal: Vec<(u32, i32, f64)> = order.iter().map(|&oid| (oid, 100, 0.0)).collect();
        assert_eq!(
            kept_oids(&equal),
            vec![17, 16, 15, 14, 13, 12, 11, 10, 9, 8],
            "order {order:?}"
        );
        // Even ids score 90 and odd ids 70: the nine of score 90 (high id first), then
        // the highest id of score 70.
        let mixed: Vec<(u32, i32, f64)> = order
            .iter()
            .map(|&oid| (oid, if oid % 2 == 0 { 90 } else { 70 }, 0.0))
            .collect();
        assert_eq!(
            kept_oids(&mixed),
            vec![16, 14, 12, 10, 8, 6, 4, 2, 0, 17],
            "order {order:?}"
        );
        // The E-value decides before the score and the id: the ten lists of E-value 0 and
        // score 10 (ids 8 to 17) beat the eight of E-value 1e-30 and score 100 (ids 0 to 7).
        let with_e: Vec<(u32, i32, f64)> = order
            .iter()
            .map(|&oid| {
                if oid < 8 {
                    (oid, 100, 1e-30)
                } else {
                    (oid, 10, 0.0)
                }
            })
            .collect();
        let expected = vec![17, 16, 15, 14, 13, 12, 11, 10, 9, 8];
        assert_eq!(kept_oids(&with_e), expected, "order {order:?}");
    }
}

#[test]
fn the_context_of_an_offset_is_the_profile_that_holds_it() {
    let offsets = [0, 399, 1130, 3482, 3772, 4621, 5035];
    assert_eq!(context_of(&offsets, 0), 0);
    assert_eq!(context_of(&offsets, 398), 0);
    assert_eq!(context_of(&offsets, 399), 1);
    assert_eq!(context_of(&offsets, 5033), 5);
    assert_eq!(context_of(&offsets, 5034), 5);
}

fn chunk_hsp(q: (i32, i32), s: (i32, i32), score: i32) -> BlastpPreliminaryHsp {
    BlastpPreliminaryHsp {
        query_start: q.0,
        query_end: q.1,
        subject_start: s.0,
        subject_end: s.1,
        gapped_query_start: q.0 + 10,
        gapped_subject_start: s.0 + 10,
        raw_score: score,
        query_context: 1,
        query_frame: 0,
        subject_frame: -2,
        query_length: 190,
        q_idx: 0,
        s_idx: 1,
    }
}

/// The chunks (first letter and letters) and the merged HSPs of a context of `length` letters whose
/// first chunk gives `first` and second chunk gives `second` (chunk positions).
fn merged_chunks(
    length: usize,
    first: Vec<BlastpPreliminaryHsp>,
    second: Vec<BlastpPreliminaryHsp>,
) -> (Vec<(usize, usize)>, Vec<BlastpPreliminaryHsp>) {
    let subject_seq = vec![0u8; length + 1];
    let chunks = context_chunks(length).unwrap();
    let pieces = chunks.iter().map(|chunk| {
        let piece = chunk_letters(&subject_seq, chunk);
        // (The piece ends with its sentinel.)
        let first = piece.as_ptr() as usize - subject_seq.as_ptr() as usize;
        (first, piece.len() - 1)
    });
    let pieces = pieces.collect();
    let mut merged = Vec::new();
    let found = chunks.iter().zip([Ok(first), Ok(second)]);
    join_chunks(&mut merged, -2, "RPSTBLASTN", found).unwrap();
    (pieces, merged)
}

// blast_engine.c:221-276,475-591, blast_hits.c:2857-3035: a context of 5,000,300 letters is
// searched as [0, 5,000,000) and [4,999,900, 5,000,300); the second chunk's HSPs move by 4,999,900.
// An HSP of the first chunk that ends past the chunk's start and one of the second that starts in
// the overlap strip merge into their union when the end diagonal of the one and the start diagonal
// of the other are less than 10 apart (an ungapped copy across the edge), and stay two HSPs at 12
// apart (a copy with a gap of 12 in the strip).
#[test]
fn a_context_above_max_dbseq_len_is_searched_in_ncbi_chunks_and_merged_across_the_overlap() {
    let length = MAX_DBSEQ_LEN + 300;
    // Ends at the first chunk's end on the diagonal 4,999,850.
    let a = chunk_hsp((0, 150), (4_999_850, 5_000_000), 300);
    // The same diagonal, from the second chunk's first letter (4,999,900).
    let b_same = chunk_hsp((50, 190), (0, 140), 280);
    // 12 diagonals apart (a gap of 12 letters in the subject).
    let b_gap = chunk_hsp((62, 190), (0, 128), 250);

    let (calls, merged) = merged_chunks(length, vec![a], vec![b_same]);
    assert_eq!(calls, vec![(0, MAX_DBSEQ_LEN), (4_999_900, 400)]);
    assert_eq!(merged.len(), 1);
    let union = merged[0];
    assert_eq!(
        (
            union.query_start,
            union.query_end,
            union.subject_start,
            union.subject_end
        ),
        (0, 190, 4_999_850, 5_000_040)
    );
    // The density of the two (580 over 290 query letters) times the union's 190.
    assert_eq!(union.raw_score, 380);
    assert_eq!(
        (union.gapped_query_start, union.gapped_subject_start),
        (10, 4_999_860)
    );

    let (calls, merged) = merged_chunks(length, vec![a], vec![b_gap]);
    assert_eq!(calls, vec![(0, MAX_DBSEQ_LEN), (4_999_900, 400)]);
    let kept: Vec<(i32, i32, i32, i32, i32, i32)> = merged
        .iter()
        .map(|hsp| {
            (
                hsp.query_start,
                hsp.query_end,
                hsp.subject_start,
                hsp.subject_end,
                hsp.gapped_subject_start,
                hsp.raw_score,
            )
        })
        .collect();
    assert_eq!(
        kept,
        vec![
            (0, 150, 4_999_850, 5_000_000, 4_999_860, 300),
            (62, 190, 4_999_900, 5_000_028, 4_999_910, 250),
        ]
    );
}

// blast_engine.c:246-259: a context of exactly MAX_DBSEQ_LEN letters is one chunk (the search
// path of every shorter context), one more letter makes a second chunk of 101 from 4,999,900.
#[test]
fn a_context_of_max_dbseq_len_letters_is_one_chunk() {
    let (calls, _) = merged_chunks(MAX_DBSEQ_LEN, Vec::new(), Vec::new());
    assert_eq!(calls, vec![(0, MAX_DBSEQ_LEN)]);
    let (calls, _) = merged_chunks(MAX_DBSEQ_LEN + 1, Vec::new(), Vec::new());
    assert_eq!(calls, vec![(0, MAX_DBSEQ_LEN), (4_999_900, 101)]);
    let (calls, _) = merged_chunks(1234, Vec::new(), Vec::new());
    assert_eq!(calls, vec![(0, 1234)]);
}

// blast_hits.c:1513-1515: two HSPs of no profile letters at the same point of the overlap strip
// (frame residue 4,999,950, residue 50 of the second chunk) have query lengths summing to 0,
// where NCBI's merge divides by zero: LOSAT's refusal of the frame, or of a protein query (frame
// 0), in the program's name
// (`common::hard_chunk_scan::chunk_merge_undefined_refusal_of`).
#[test]
fn an_undefined_merge_across_the_overlap_is_the_refusal_of_the_frame() {
    let first = chunk_hsp((100, 100), (4_999_950, 4_999_950), 30);
    let second = chunk_hsp((100, 100), (50, 50), 30);
    let chunks = context_chunks(MAX_DBSEQ_LEN + 300).unwrap();
    for (frame, program, target) in [
        (-2, "RPSTBLASTN", "query frame -2"),
        (0, "RPSBLAST", "query"),
    ] {
        let mut merged = Vec::new();
        let found = chunks.iter().zip([Ok(vec![first]), Ok(vec![second])]);
        let error = join_chunks(&mut merged, frame, program, found).unwrap_err();
        assert!(merged.is_empty());
        assert!(error
            .downcast_ref::<crate::algorithm::common::hard_chunk_scan::ShortChunkSeedRefusal>()
            .is_some());
        assert_eq!(
            error.to_string(),
            format!(
                "{program}: {target} has alignments across a chunk overlap whose merged score \
                 calculation is undefined in NCBI BLAST+ (zero length sum or out-of-range scaled \
                 score); LOSAT's {program} does not support it"
            )
        );
    }
}

// The first error in the chunks' order ends the context.
#[test]
fn the_first_error_of_the_chunks_is_the_contexts() {
    let chunks = context_chunks(MAX_DBSEQ_LEN + 300).unwrap();
    let hsp = chunk_hsp((0, 150), (10, 160), 300);
    for (first, second, error) in [
        (Ok(vec![hsp]), Err(anyhow::anyhow!("b")), "b"),
        (Err(anyhow::anyhow!("a")), Err(anyhow::anyhow!("b")), "a"),
    ] {
        let mut out = Vec::new();
        let found = chunks.iter().zip([first, second]);
        let ended = join_chunks(&mut out, 0, "RPSBLAST", found).unwrap_err();
        assert_eq!(ended.to_string(), error);
        assert!(out.is_empty());
    }
}

fn lcg(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*state >> 33) as usize % below
}

/// Profiles of a volume, a query made of pieces of them, and initial HSPs on it.
struct GappedCase {
    rows: Vec<[i32; 28]>,
    offsets: Vec<i32>,
    subject_seq: Vec<u8>,
    init_hsps: Vec<RpsInitHsp>,
}

impl GappedCase {
    /// Six profiles, the fourth a copy of the second, so that alignments of the two tie; 60 pieces of
    /// them in the query with changed and dropped letters, and four initial HSPs on each piece, some
    /// off its diagonal.
    fn new(seed: u64) -> Self {
        let state = &mut seed.wrapping_add(1);
        let mut profiles: Vec<Vec<usize>> = [90, 70, 40, 70, 120, 60]
            .iter()
            .map(|&length| (0..length).map(|_| 1 + lcg(state, 20)).collect())
            .collect();
        profiles[3] = profiles[1].clone();
        let mut case = Self {
            rows: Vec::new(),
            offsets: vec![0],
            subject_seq: Vec::new(),
            init_hsps: Vec::new(),
        };
        let mut scores = [0i32; 28];
        for profile in &profiles {
            // (A row's scores follow from its letter, so that a copy has the same rows.)
            case.rows.extend(profile.iter().map(|&letter| {
                for (other, score) in scores.iter_mut().enumerate() {
                    *score = -((other * 7 + letter * 5) as i32 % 5);
                }
                scores[letter] = 6;
                scores
            }));
            case.rows.push([-32768; 28]);
            case.offsets.push(case.rows.len() as i32);
        }
        let mut pieces = Vec::new();
        for _ in 0..60 {
            let of = lcg(state, profiles.len());
            let start = lcg(state, profiles[of].len() - 20);
            let length = 20 + lcg(state, profiles[of].len() - 20 - start + 1);
            pieces.push((of, start, case.subject_seq.len()));
            for &letter in &profiles[of][start..start + length] {
                match lcg(state, 12) {
                    0 => {}
                    1 => case.subject_seq.push(1 + lcg(state, 20) as u8),
                    _ => case.subject_seq.push(letter as u8),
                }
            }
        }
        let letters = case.subject_seq.len();
        case.subject_seq.push(0);
        for (of, start, at) in pieces {
            for _ in 0..4 {
                let along = lcg(state, 18);
                let length = 3 + lcg(state, 12);
                let (q, s) = (start + along, at + along + lcg(state, 3));
                if q + length <= profiles[of].len() && s + length <= letters {
                    case.add(of, q, s, length);
                }
            }
        }
        case
    }

    /// An initial HSP of `length` letters from the row `q` of the profile `of` and the letter `s`.
    fn add(&mut self, of: usize, q: usize, s: usize, length: usize) {
        let q = self.offsets[of] as usize + q;
        let score = (0..length)
            .map(|step| self.rows[q + step][usize::from(self.subject_seq[s + step])])
            .sum();
        self.init_hsps.push(RpsInitHsp {
            q_off: (q + length / 2) as i32,
            s_off: (s + length / 2) as i32,
            ungapped: crate::algorithm::blastp::extension::BlastpUngappedData {
                q_start: q as i32,
                s_start: s as i32,
                length: length as i32,
                score,
            },
        });
    }

    fn prelim(&self, concat_length: i32, hit_cutoff: i32) -> RpsPrelim<'_> {
        RpsPrelim {
            word: RpsWordParams {
                rows: super::super::RpsRows {
                    rows: &self.rows,
                    length: self.rows.len(),
                    past: None,
                },
                window: 40,
                cutoff: 1,
                dropoff: 20,
            },
            rows: &self.rows,
            offsets: &self.offsets,
            scores: ScoreCheck {
                checked: None,
                alphabet: 28,
                program: "RPSBLAST",
            },
            concat_length,
            gap_open: 11,
            gap_extend: 1,
            x_drop_gapped: 38,
            hit_cutoff,
            karlin: KarlinParams {
                lambda: 0.267,
                k: 0.041,
                h: 0.14,
                alpha: 1.9,
                beta: -30.0,
            },
            stats: EvalueStats::new(None, 1),
            prelim_evalue: 10.0,
            prelim_hitlist_size: 500,
            query_index: 0,
            program: "RPSBLAST",
        }
    }

    /// The length of the concatenation: the rows without the last sentinel.
    fn length(&self) -> i32 {
        self.rows.len() as i32 - 1
    }

    /// The query's HSPs, or its refusal, by NCBI's loop: one tree for all initial HSPs, whose HSPs
    /// go to the purge in the order in which the loop makes them.
    fn ncbi(&self, concat_length: i32, hit_cutoff: i32) -> String {
        let prelim = self.prelim(concat_length, hit_cutoff);
        let mut init_hsps = self.init_hsps.clone();
        sort_init_hsps_by_score(&mut init_hsps);
        let order: Vec<u64> = (0..init_hsps.len() as u64).collect();
        let hsps = prelim.gapped_score_of_tree(
            &order,
            (0, concat_length + 1),
            &init_hsps,
            &mut RpsProfileScratch::default(),
            &self.subject_seq,
        );
        let hsps = hsps.map(|mut hsps| {
            purge_hsps_with_common_endpoints(&mut hsps, |hsp| hsp);
            hsps.sort_by(score_compare);
            hsps
        });
        printed(hsps.map_err(|(_, refusal)| refusal))
    }

    /// Checks `finish_chunk` against NCBI's loop at 1, 2 and 8 threads, and returns its result.
    fn check(&self, concat_length: i32, hit_cutoff: i32) -> String {
        let ncbi = self.ncbi(concat_length, hit_cutoff);
        for threads in [1, 2, 8] {
            crate::utils::threading::with_search_pool(threads, "RPSBLAST", |pool| {
                let free = super::super::shares::FreeList::new();
                let shares = ProfileShares { pool, free: &free };
                let prelim = self.prelim(concat_length, hit_cutoff);
                for _ in 0..3 {
                    let mut init_hsps = self.init_hsps.clone();
                    let hsps =
                        prelim.finish_chunk(shares, &mut init_hsps, false, &self.subject_seq, 0);
                    assert!(printed(hsps) == ncbi, "{threads} threads");
                }
                Ok(())
            })
            .unwrap();
        }
        ncbi
    }
}

fn printed(hsps: Result<Vec<BlastpPreliminaryHsp>>) -> String {
    match hsps {
        Ok(hsps) => hsps.iter().map(|hsp| format!("{hsp:?}\n")).collect(),
        Err(refusal) => refusal.to_string(),
    }
}

// blast_gapalign.c:3850-4087: a tree for each profile gives the HSPs of NCBI's one tree, in its
// order also where the HSPs of two profiles tie, and with a cutoff of 0 or less, which keeps
// alignments without letters.
#[test]
fn a_tree_for_each_profile_gives_the_hsps_of_ncbis_tree() {
    let mut kept = 0;
    for seed in 0..40 {
        let case = GappedCase::new(seed);
        for cutoff in [40, 25, 1, 0, -3] {
            kept += case.check(case.length(), cutoff).lines().count();
        }
    }
    assert!(kept > 5_000, "{kept}");
}

// blast_itree.c:603-657: with an `Lc` below the rows the regions of the last profiles are past the
// tree's end, where a second one is LOSAT's refusal: also one of another profile than the first.
#[test]
fn two_profiles_past_the_trees_end_are_refused_and_one_alignment_is_not() {
    let refusal = "where two gapped alignments of a query start past position";
    let (mut refused, mut searched) = (0, 0);
    for seed in 0..20 {
        let case = GappedCase::new(seed);
        for profile in 1..6 {
            let result = case.check(case.offsets[profile] - 5, 25);
            match result.contains(refusal) {
                true => refused += 1,
                false => searched += 1,
            }
        }
    }
    assert!(refused > 50, "{refused} {searched}");
    // One alignment of each profile; those of the fifth and the sixth profile start past the end.
    let mut case = GappedCase::new(3);
    let profile = |case: &GappedCase, of: usize| -> Vec<u8> {
        let rows = &case.rows[case.offsets[of] as usize..case.offsets[of + 1] as usize - 1];
        let letter = |row: &[i32; 28]| row.iter().position(|&score| score == 6).unwrap();
        rows.iter().map(|row| letter(row) as u8).collect()
    };
    for (profiles, is_refused) in [
        (&[0, 1, 4][..], false),
        (&[0, 4, 5], true),
        (&[5, 4], true),
        (&[5], false),
    ] {
        case.subject_seq.clear();
        case.init_hsps.clear();
        for &of in profiles {
            let letters = profile(&case, of);
            case.subject_seq.extend(letters);
        }
        case.subject_seq.push(0);
        let mut at = 0;
        for &of in profiles {
            case.add(of, 10, at + 10, 20);
            at += (case.offsets[of + 1] - case.offsets[of]) as usize - 1;
        }
        let result = case.check(case.offsets[4] - 20, 25);
        assert_eq!(
            result.contains(refusal),
            is_refused,
            "{profiles:?} {result}"
        );
        if !is_refused {
            assert_eq!(result.lines().count(), profiles.len());
        }
    }
}

// The refusal of a query is the first one in the order of its initial HSPs, whichever profile comes
// first in the volume.
#[test]
fn the_first_refusal_of_the_initial_hsps_is_the_querys() {
    let of_two = "extend an ungapped alignment across two profiles";
    let of_scores = "a score of -200000000";
    for (crossing, low) in [(1, 4), (4, 1)] {
        for (above, first) in [(crossing, of_two), (low, of_scores)] {
            let mut case = GappedCase::new(5);
            case.init_hsps.retain(|init| init.ungapped.score < 60);
            case.rows[case.offsets[low] as usize + 7][27] = -200_000_000;
            case.add(low, 20, 0, 12);
            case.add(crossing, 0, 0, 12);
            // Its first row is the sentinel of the profile before.
            let [.., of_low, of_crossing] = &mut case.init_hsps[..] else {
                unreachable!()
            };
            of_crossing.ungapped.q_start -= 1;
            for (of, init) in [(low, of_low), (crossing, of_crossing)] {
                init.ungapped.score = if of == above { 1_000 } else { 900 };
            }
            let result = case.check(case.length(), 25);
            assert!(result.contains(first), "{crossing} {low} {above}: {result}");
        }
    }
}
