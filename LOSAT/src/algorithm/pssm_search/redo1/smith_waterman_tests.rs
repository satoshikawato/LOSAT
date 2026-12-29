//! Tests of the Smith-Waterman redo of one match on a hand-made profile: a consensus with all
//! frequency ratios 0 (BLOSUM62's rows of its letters), the redo's scaled block, and RPS-BLAST's
//! roles (the profile is the redo's query, the user's query its subject).

use super::super::{FrameSeg, FrameSubject, ProteinSubject, PssmRedo1, RedoLink, SCALING_FACTOR};
use super::*;
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::blastp::hsp::{BlastpHitList, BlastpHsp};
use crate::algorithm::blastp::x_prelim_compact::XPrelimHsp;
use crate::algorithm::blastp::x_redo_subjects::XRedoSubjects;
use crate::algorithm::pssm_search::evalue::EvalueStats;
use crate::algorithm::pssm_search::gapalign::PssmGapScratch;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::config::ScoringMatrix;
use crate::core::composition_adjustment::compo_scale::PosMatrixInfo;
use crate::core::composition_adjustment::smith_waterman::evalue_from_score;
use crate::core::link_hsps::LinkContext;
use crate::core::psi::KarlinBlk;
use crate::stats::KarlinParams;
use crate::utils::glibc_fma_libm::GlibcLibm;
use crate::utils::matrix::aa_char_to_ncbistdaa;

pub(in super::super) fn encode(text: &str) -> Vec<u8> {
    text.bytes().map(aa_char_to_ncbistdaa).collect()
}

/// The matrix information of a profile whose frequency ratios are all 0.
pub(in super::super) fn info_of(consensus: &[u8]) -> PosMatrixInfo {
    let sbp = crate::algorithm::pssm_search::in_pssm::score_block(
        ScoringMatrix::Blosum62,
        KarlinBlk {
            lambda: 0.267,
            k: 0.041,
            h: 0.14,
        },
    )
    .unwrap();
    PosMatrixInfo::new(
        consensus,
        consensus.iter().map(|_| [0.0; 28]),
        &sbp,
        SCALING_FACTOR,
        KarlinBlk {
            lambda: 0.3176,
            k: 0.134,
            h: 0.4012,
        },
    )
    .unwrap()
}

/// The redo run of RPS-BLAST for `consensus`: Lambda over the scale, K, the zero PSSM.
fn run_of(consensus: &[u8]) -> RedoRun<'_> {
    let k = 1.2 * 0.041;
    RedoRun::new(
        consensus,
        consensus,
        KarlinParams {
            lambda: 0.267 / SCALING_FACTOR,
            k,
            h: 0.14,
            alpha: 1.9,
            beta: -30.0,
        },
        k.glibc_ln(),
        (11, 1),
        (25.0, 0),
        QueryPssm::new(vec![
            [0; crate::core::blast_util::BLASTAA_SIZE];
            consensus.len()
        ]),
        PssmGapScratch::new(),
    )
    .with_bound_check()
}

fn redo_match(
    info: &PosMatrixInfo,
    length: usize,
    search_space: i64,
    expect: f64,
) -> RedoMatch<'_> {
    RedoMatch {
        info,
        stats: EvalueStats::new(None, search_space),
        expect_value: expect,
        query_length: length as i32,
        rps_roles: true,
        matrix: ScoringMatrix::Blosum62,
        link: None,
    }
}

/// A preliminary HSP of the profile's `q` and the subject's `s` (only the first HSP's ends and the
/// number of HSPs reach the Smith-Waterman redo).
fn hsp(q: (i32, i32), s: (i32, i32), score: i32) -> BlastpPreliminaryHsp {
    BlastpPreliminaryHsp {
        query_start: q.0,
        query_end: q.1,
        subject_start: s.0,
        subject_end: s.1,
        gapped_query_start: q.0,
        gapped_subject_start: s.0,
        raw_score: score,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 0,
        q_idx: 0,
        s_idx: 0,
    }
}

const PROFILE: &str = "MKVLWAALLVTFLAGCQAKVEQAVETEPEPELRQQTEWQSGQRWELALGRFWDYLRWVQTLSEQVQEELLSSQ";

/// The subject: the profile's letters twice, the second copy with two changes, between letters
/// that SEG leaves (`segmasker -window 10 -locut 1.8 -hicut 2.1` masks none of the subject).
fn two_copies() -> Vec<u8> {
    let first = PROFILE;
    let second = PROFILE
        .replacen("WAAL", "WGAL", 1)
        .replacen("RQQ", "RNQ", 1);
    encode(&format!("HRDYCWTENI{first}WDKHNCPYTRFIGM{second}YCHWRDTN"))
}

// Two preliminary HSPs: the redo finds the two copies, the first copy first (the higher score);
// the window's list has the last one first, and the evaluated list is sorted by score.
#[test]
fn several_hsps_give_several_alignments() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let mut run = run_of(&consensus);
    let mut sw = PssmSwScratch::new();
    let mut heap = BlastCompoHeap::new(500, 0.002);
    let n = consensus.len() as i32;
    let hsps = [
        hsp((0, n), (10, 10 + n), 300),
        hsp((0, n), (n + 24, 2 * n + 24), 250),
    ];
    let matching = redo_match(&info, consensus.len(), 20_000, 10.0);
    let alignments = matching
        .redo_one_match_smith_waterman(
            &mut run,
            RedoScale::COMPO,
            &mut sw,
            &mut heap,
            7,
            &hsps,
            &subject,
        )
        .unwrap();
    assert_eq!(alignments.len(), 2, "{alignments:?}");
    assert!(
        alignments[0].match_start > alignments[1].match_start,
        "{alignments:?}"
    );
    assert!(alignments[1].score > alignments[0].score, "{alignments:?}");
    assert_eq!(
        (alignments[1].query_start, alignments[1].match_start),
        (0, 10)
    );
    assert_eq!(alignments[1].query_end, n);
    // The rule of a position-based adjustment.
    assert!(alignments
        .iter()
        .all(|align| align.rule == EMatrixAdjustRule::CompoScaleOldMatrix));
    let mut run = run_of(&consensus);
    let (list, best_score, best_evalue) = matching
        .redo_match_smith_waterman(&mut run, &mut sw, &mut heap, 7, &hsps, &subject)
        .unwrap()
        .unwrap();
    assert_eq!(list.oid, 7);
    assert_eq!(list.hsps.len(), 2);
    assert!(list.hsps[0].raw_score >= list.hsps[1].raw_score);
    assert_eq!(list.hsps[0].s_start, 11);
    assert_eq!(best_score, alignments[1].score);
    assert_eq!(best_evalue, list.hsps[0].e_value);
    // The heap is asked only: it stays empty.
    assert_eq!(heap.n, 0);
}

/// psiblast's `-sum_stats true` link of the redo (`RedoLink`) at the cutoff score `cutoff`, on a
/// search space of `search_space`, at the scale `scale`.
fn link_at(cutoff: i32, query_length: i32, search_space: i64, scale: RedoScale) -> RedoLink {
    RedoLink::new_with_scale(
        cutoff,
        LinkContext {
            lambda: 0.267,
            log_k: 0.041f64.glibc_ln(),
            query_length,
            length_adjustment: 0,
            eff_searchsp: search_space,
        },
        scale,
    )
}

// `evaluate` is a copy of `redo_match`'s steps after the window (DECISIONS 63 of line PS): the X-drop
// redo's alignments through it give `redo_match`'s list, with psiblast's link of the alignments
// (`-sum_stats true`, `link_redone`) and without it.
#[test]
fn the_evaluation_is_the_x_drop_redos() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let n = consensus.len() as i32;
    for hsps in [
        vec![
            hsp((0, n), (10, 10 + n), 300),
            hsp((0, n), (n + 24, 2 * n + 24), 250),
        ],
        vec![hsp((0, n), (n + 24, 2 * n + 24), 250)],
        vec![hsp((0, 30), (10, 40), 90), hsp((20, n), (30, 10 + n), 120)],
    ] {
        for (search_space, expect) in [(20_000, 10.0), (20_000, 1e-60), (1_000_000_000_000, 10.0)] {
            for cutoff in [None, Some(1), Some(100)] {
                let mut matching = redo_match(&info, consensus.len(), search_space, expect);
                matching.link =
                    cutoff.map(|cutoff| link_at(cutoff, n, search_space, RedoScale::COMPO));
                let mut run = run_of(&consensus);
                let alignments = matching.redo_one_match(&mut run, &hsps, &subject);
                let copied =
                    matching.evaluate(&run, RedoScale::COMPO, 7, &hsps, &subject, alignments);
                let original = matching.redo_match(&mut run_of(&consensus), 7, &hsps, &subject);
                assert_eq!(format!("{copied:?}"), format!("{original:?}"));
            }
        }
    }
}

/// `two_copies` with a stretch of one letter between the copies, which SEG masks (the redo's
/// `subject_maybe_biased`).
fn low_complexity_between() -> Vec<u8> {
    let second = PROFILE
        .replacen("WAAL", "WGAL", 1)
        .replacen("RQQ", "RNQ", 1);
    encode(&format!(
        "HRDYCWTENI{PROFILE}QQQQQQQQQQQQQQ{second}YCHWRDTN"
    ))
}

// `redo_windows` (rpstblastn's redo) is a copy of `redo_match`'s steps (DECISIONS 63 S3): its
// instance of a protein subject, one window over the whole subject, gives `redo_match`'s list.
// The subjects reach the copy's branches: SEG masks a stretch of `low_complexity_between`
// (`subject_maybe_biased`), a subject of X alone has no true amino acid (`adjust_search_failed`),
// and the redo links its alignments where psiblast's `-sum_stats true` does (`link`).
#[test]
fn the_window_copy_is_the_x_drop_redo() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let n = consensus.len() as i32;
    let biased = low_complexity_between();
    assert!(!crate::utils::seg::SegMasker::new(10, 1.8, 2.1)
        .mask_sequence(&biased)
        .is_empty());
    let all_x = vec![aa_char_to_ncbistdaa(b'X'); biased.len()];
    let mut found = [0usize; 3];
    for (index, subject) in [two_copies(), biased, all_x].iter().enumerate() {
        for hsps in [
            vec![
                hsp((0, n), (10, 10 + n), 300),
                hsp((0, n), (n + 24, 2 * n + 24), 250),
            ],
            vec![hsp((0, n), (n + 24, 2 * n + 24), 250)],
            vec![hsp((0, 30), (10, 40), 90), hsp((20, n), (30, 10 + n), 120)],
            vec![hsp((0, 30), (10, 40), 90), hsp((0, 30), (10, 40), 90)],
            vec![
                hsp((0, 30), (10, 40), 90),
                hsp((0, 30), (n + 24, n + 54), 80),
            ],
        ] {
            for (search_space, expect) in
                [(20_000, 10.0), (20_000, 1e-60), (1_000_000_000_000, 10.0)]
            {
                for cutoff in [None, Some(1), Some(100)] {
                    let mut matching = redo_match(&info, consensus.len(), search_space, expect);
                    matching.link =
                        cutoff.map(|cutoff| link_at(cutoff, n, search_space, RedoScale::COMPO));
                    let copied = matching.redo_windows(
                        &mut run_of(&consensus),
                        7,
                        &hsps,
                        subject,
                        ProteinSubject,
                    );
                    let original = matching.redo_match(&mut run_of(&consensus), 7, &hsps, subject);
                    assert_eq!(format!("{copied:?}"), format!("{original:?}"));
                    found[index] += usize::from(original.is_some());
                }
            }
        }
    }
    // Alignments on both subjects of letters; none where no letter is a true amino acid.
    assert!(found[0] > 0 && found[1] > 0, "{found:?}");
    assert_eq!(found[2], 0);
}

// One preliminary HSP: the redo stops after its first alignment (`window->hspcnt` above 1).
#[test]
fn one_hsp_gives_one_alignment() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let mut run = run_of(&consensus);
    let n = consensus.len() as i32;
    let alignments = redo_match(&info, consensus.len(), 20_000, 10.0)
        .redo_one_match_smith_waterman(
            &mut run,
            RedoScale::COMPO,
            &mut PssmSwScratch::new(),
            &mut BlastCompoHeap::new(500, 0.002),
            7,
            &[hsp((0, n), (10, 10 + n), 300)],
            &subject,
        )
        .unwrap();
    assert_eq!(alignments.len(), 1);
    assert_eq!(alignments[0].match_start, 10, "{alignments:?}");
}

// The first alignment's significance: its e-value below `-evalue`, and the heap of redone
// matches would insert it; otherwise the match gets no alignment at all.
#[test]
fn the_first_alignment_must_be_significant_and_wanted_by_the_heap() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let n = consensus.len() as i32;
    let hsps = [
        hsp((0, n), (10, 10 + n), 300),
        hsp((0, n), (n + 24, 2 * n + 24), 250),
    ];
    let alignments = |expect: f64, heap: &mut BlastCompoHeap| {
        let mut run = run_of(&consensus);
        redo_match(&info, consensus.len(), 20_000, expect)
            .redo_one_match_smith_waterman(
                &mut run,
                RedoScale::COMPO,
                &mut PssmSwScratch::new(),
                heap,
                7,
                &hsps,
                &subject,
            )
            .unwrap()
            .len()
    };
    assert_eq!(alignments(10.0, &mut BlastCompoHeap::new(500, 0.002)), 2);
    // An e-value threshold below every alignment's.
    assert_eq!(alignments(1e-300, &mut BlastCompoHeap::new(500, 0.002)), 0);
    // A full heap whose worst match is better: `BlastCompo_HeapWouldInsert` says no.
    let mut full = BlastCompoHeap::new(1, 0.0);
    full.insert(
        BlastpHspList {
            oid: 1,
            query_index: 0,
            hsps: Vec::new(),
            best_evalue: 1e-300,
        },
        1e-300,
        i32::MAX,
        1,
    );
    assert_eq!(alignments(10.0, &mut full), 0);
}

// An alignment of score 0 that passes the threshold (a search space of 1): with nothing positive
// at (0, 0) the X-drop alignment has no operations and NCBI's redo of the match fails (no HSP);
// after a range forbids the positive cell at (0, 0), NCBI finds that alignment again and again.
// RPS-BLAST drops the failed profile and refuses the endless one (`SwMatchFailure::for_rps`).
#[test]
fn alignments_of_score_zero_fail_or_never_end() {
    let consensus = encode("W");
    let info = info_of(&consensus);
    let matching = redo_match(&info, 1, 1, 10.0);
    let subject = encode("A");
    let outcome = matching.redo_one_match_smith_waterman(
        &mut run_of(&consensus),
        RedoScale::COMPO,
        &mut PssmSwScratch::new(),
        &mut BlastCompoHeap::new(500, 0.002),
        0,
        &[hsp((0, 1), (0, 1), 1)],
        &subject,
    );
    assert_eq!(outcome.map(|list| list.len()), Err(SwMatchFailure::Failed));
    assert_eq!(SwMatchFailure::Failed.for_rps::<()>(), Ok(None));
    let subject = encode("W");
    let hsps = [hsp((0, 1), (0, 1), 11), hsp((0, 1), (0, 1), 11)];
    let outcome = matching.redo_one_match_smith_waterman(
        &mut run_of(&consensus),
        RedoScale::COMPO,
        &mut PssmSwScratch::new(),
        &mut BlastCompoHeap::new(500, 0.002),
        0,
        &hsps,
        &subject,
    );
    assert_eq!(outcome.unwrap_err(), SwMatchFailure::Endless);
    assert_eq!(SwMatchFailure::Endless.for_rps::<()>(), Err(SwEndless));
    // With one HSP the loop stops after the first alignment.
    let outcome = matching.redo_one_match_smith_waterman(
        &mut run_of(&consensus),
        RedoScale::COMPO,
        &mut PssmSwScratch::new(),
        &mut BlastCompoHeap::new(500, 0.002),
        0,
        &hsps[..1],
        &subject,
    );
    assert_eq!(outcome.map(|list| list.len()), Ok(1));
}

// The regime of a significant score 0 with two or more HSPs is decided at the first alignment by
// profile row 0 against the subject's first letter: positive, NCBI never ends (the refusal);
// otherwise NCBI makes every positive alignment, then fails and drops the match. With a score of 0
// not significant (a large search space) the same windows run the loop as usual.
#[test]
fn a_significant_score_zero_is_decided_by_the_first_cell() {
    let two = [hsp((0, 2), (0, 2), 11), hsp((0, 2), (0, 2), 11)];
    let outcome = |profile: &str, subject: &str, search_space: i64| {
        let consensus = encode(profile);
        let info = info_of(&consensus);
        redo_match(&info, consensus.len(), search_space, 10.0)
            .redo_one_match_smith_waterman(
                &mut run_of(&consensus),
                RedoScale::COMPO,
                &mut PssmSwScratch::new(),
                &mut BlastCompoHeap::new(500, 0.002),
                0,
                &two,
                &encode(subject),
            )
            .map(|list| list.len())
    };
    // W against W first: never ends in NCBI.
    assert_eq!(outcome("WCWC", "WCWC", 1), Err(SwMatchFailure::Endless));
    // A against K first (negative), W against W after: every positive alignment, then the
    // failed redo.
    assert_eq!(outcome("AWCH", "KWCH", 1), Err(SwMatchFailure::Failed));
    // The score of 0 not significant: the positive alignments.
    assert!(matches!(outcome("AWCH", "KWCH", 1_000), Ok(n) if n >= 1));
}

/// A translation buffer of `6 * L + 3` bytes for `L` letters of `plus1` (`GET_NUCL_LENGTH` gives
/// `3 * L + 1` nucleotides: frame +1 and frame -1 of `L` letters, the subject length of
/// `s_GetSubjectLength` `L`) with `plus1` in frame +1 and `minus1` in frame -1, every other byte
/// 0, and its six frames by context.
fn translation_buffer(
    plus1: &[u8],
    minus1: Option<&[u8]>,
) -> (Vec<u8>, Vec<std::ops::Range<usize>>) {
    use crate::core::composition_adjustment::redo_alignment::{
        get_nucl_length, get_translated_length,
    };
    let length = 6 * plus1.len() + 3;
    let nucl_length = get_nucl_length(length as i32);
    let mut ranges = Vec::new();
    let mut offset = 0usize;
    for f in 0..6 {
        let letters = get_translated_length(nucl_length, f) as usize;
        ranges.push(offset..offset + letters);
        offset += letters + 1;
    }
    let mut buffer = vec![0u8; length];
    buffer[ranges[0].clone()].copy_from_slice(plus1);
    if let Some(minus1) = minus1 {
        buffer[ranges[3].clone()].copy_from_slice(minus1);
    }
    (buffer, ranges)
}

/// `hsps` in the frame `frame`.
fn in_frame(hsps: &[BlastpPreliminaryHsp], frame: i32) -> Vec<BlastpPreliminaryHsp> {
    hsps.iter()
        .map(|hsp| BlastpPreliminaryHsp {
            subject_frame: frame,
            ..*hsp
        })
        .collect()
}

// rpstblastn's Smith-Waterman redo of frames (item PS12c) on a translation buffer whose frame +1
// is the protein subject and the only frame with HSPs: one window, the whole frame (a frame
// shorter than NCBI's window border; no stop letter, so the composition is the whole window's),
// whose redo and evaluation give the protein redo's list, the frame aside. The subjects and HSPs
// reach one and two alignments, the near-identical test, the significance stop and a window
// without a true amino acid.
#[test]
fn a_translated_subject_of_one_frame_is_redone_as_the_protein_subject() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let n = consensus.len() as i32;
    let one_copy = encode(&format!("HRDYCWTENI{PROFILE}YCHWRDTN"));
    let all_x = vec![aa_char_to_ncbistdaa(b'X'); one_copy.len()];
    let mut found = 0;
    for protein in [&one_copy, &all_x] {
        let (buffer, ranges) = translation_buffer(protein, None);
        let frames: Vec<&[u8]> = ranges.iter().map(|range| &buffer[range.clone()]).collect();
        for hsps in [
            vec![hsp((0, n), (10, 10 + n), 300)],
            vec![hsp((0, 30), (10, 40), 90), hsp((20, n), (30, 10 + n), 120)],
            vec![hsp((0, n), (10, 10 + n), 300), hsp((0, 30), (10, 40), 90)],
        ] {
            for (search_space, expect) in
                [(20_000, 10.0), (20_000, 1e-60), (1_000_000_000_000, 10.0)]
            {
                let matching = redo_match(&info, consensus.len(), search_space, expect);
                let original = matching.redo_match_smith_waterman(
                    &mut run_of(&consensus),
                    &mut PssmSwScratch::new(),
                    &mut BlastCompoHeap::new(500, 0.002),
                    7,
                    &hsps,
                    protein,
                );
                let framed = matching
                    .redo_windows_smith_waterman(
                        &mut run_of(&consensus),
                        &mut PssmSwScratch::new(),
                        &mut BlastCompoHeap::new(500, 0.002),
                        7,
                        &in_frame(&hsps, 1),
                        &buffer,
                        FrameSubject {
                            frames: &frames,
                            segs: &FrameSeg::for_contexts(6),
                        },
                    )
                    .map(|list| {
                        list.map(|(mut list, score, evalue)| {
                            for hsp in &mut list.hsps {
                                assert_eq!(hsp.subject_frame, 1);
                                hsp.subject_frame = 0;
                            }
                            (list, score, evalue)
                        })
                    });
                assert_eq!(format!("{framed:?}"), format!("{original:?}"));
                found += usize::from(matches!(original, Ok(Some(_))));
            }
        }
    }
    assert!(found > 0);
}

// Each frame with HSPs is a window of its own, redone alone and adjusted to its own letters
// (frames +1 and -1 holding the same protein give the same alignment); the windows add to one
// list, the frames kept, and only the match's first alignment asks the heap (a full heap that
// would not insert stops both windows' first rounds while the list is empty).
#[test]
fn each_frame_is_a_window() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let n = consensus.len() as i32;
    let protein = encode(&format!("HRDYCWTENI{PROFILE}YCHWRDTN"));
    let (buffer, ranges) = translation_buffer(&protein, Some(&protein));
    let frames: Vec<&[u8]> = ranges.iter().map(|range| &buffer[range.clone()]).collect();
    let mut hsps = in_frame(&[hsp((0, n), (10, 10 + n), 300)], 1);
    hsps.extend(in_frame(&[hsp((0, n), (10, 10 + n), 300)], -1));
    let matching = redo_match(&info, consensus.len(), 20_000, 10.0);
    let redo = |heap: &mut BlastCompoHeap| {
        matching
            .redo_windows_smith_waterman(
                &mut run_of(&consensus),
                &mut PssmSwScratch::new(),
                heap,
                7,
                &hsps,
                &buffer,
                FrameSubject {
                    frames: &frames,
                    segs: &FrameSeg::for_contexts(6),
                },
            )
            .unwrap()
    };
    let (list, _, _) = redo(&mut BlastCompoHeap::new(500, 0.002)).unwrap();
    let mut frames_of: Vec<i32> = list.hsps.iter().map(|hsp| hsp.subject_frame).collect();
    frames_of.sort_unstable();
    assert_eq!(frames_of, [-1, 1]);
    assert_eq!(list.hsps[0].raw_score, list.hsps[1].raw_score);
    assert_eq!(list.hsps[0].s_start, list.hsps[1].s_start);
    let (protein_list, _, _) = matching
        .redo_match_smith_waterman(
            &mut run_of(&consensus),
            &mut PssmSwScratch::new(),
            &mut BlastCompoHeap::new(500, 0.002),
            7,
            &[hsp((0, n), (10, 10 + n), 300)],
            &protein,
        )
        .unwrap()
        .unwrap();
    assert_eq!(list.hsps[0].raw_score, protein_list.hsps[0].raw_score);
    let mut full = BlastCompoHeap::new(1, 0.0);
    full.insert(
        BlastpHspList {
            oid: 1,
            query_index: 0,
            hsps: Vec::new(),
            best_evalue: 1e-300,
        },
        1e-300,
        i32::MAX,
        1,
    );
    assert!(redo(&mut full).is_none());
}

// A window's significant score of 0 is decided by profile row 0 against the window's first
// letter, as for a protein subject: positive, NCBI never ends (the refusal); otherwise the failed
// redo drops the match.
#[test]
fn a_windows_significant_score_zero_is_decided_by_its_first_cell() {
    let outcome = |profile: &str, subject: &str| {
        let consensus = encode(profile);
        let info = info_of(&consensus);
        let (buffer, ranges) = translation_buffer(&encode(subject), None);
        let frames: Vec<&[u8]> = ranges.iter().map(|range| &buffer[range.clone()]).collect();
        let two = in_frame(&[hsp((0, 2), (0, 2), 11), hsp((0, 2), (0, 2), 11)], 1);
        redo_match(&info, consensus.len(), 1, 10.0)
            .redo_windows_smith_waterman(
                &mut run_of(&consensus),
                &mut PssmSwScratch::new(),
                &mut BlastCompoHeap::new(500, 0.002),
                0,
                &two,
                &buffer,
                FrameSubject {
                    frames: &frames,
                    segs: &FrameSeg::for_contexts(6),
                },
            )
            .map(|list| list.map(|list| list.0.hsps.len()))
    };
    assert_eq!(outcome("WCWC", "WCWC"), Err(SwEndless));
    assert_eq!(outcome("AWCH", "KWCH"), Ok(None));
}

// `s_EvalueFromScore` reads the search space whatever the Gumbel block.
#[test]
fn the_evalue_of_a_score_is_karlin_altschuls() {
    let lambda = 0.267 / SCALING_FACTOR;
    let log_k = (1.2f64 * 0.041).glibc_ln();
    assert_eq!(
        evalue_from_score(3200, lambda, log_k, 1e6),
        1e6 * (-(lambda * 3200.0) + log_k).glibc_exp()
    );
    assert_eq!(evalue_from_score(0, lambda, log_k, 1.0), log_k.glibc_exp());
}

/// BLOSUM62's rows of `consensus`'s letters: the PSSM as psiblast's redo reads it without
/// composition-based statistics (the search's rows, unscaled).
pub(in super::super) fn blosum62_rows(
    consensus: &[u8],
) -> Vec<[i32; crate::core::blast_util::BLASTAA_SIZE]> {
    consensus
        .iter()
        .map(|&q| {
            let mut row = [0; crate::core::blast_util::BLASTAA_SIZE];
            for (s, cell) in row.iter_mut().enumerate() {
                *cell = crate::utils::matrix::standard_score(ScoringMatrix::Blosum62, q, s as u8);
            }
            row
        })
        .collect()
}

/// psiblast's redo run of `consensus` on the rows `rows` at the scale `scale`: Lambda over the
/// scale's factor, the matrix information's K `k`.
fn run_at_scale(
    consensus: &[u8],
    rows: Vec<[i32; crate::core::blast_util::BLASTAA_SIZE]>,
    k: f64,
    scale: RedoScale,
) -> RedoRun<'_> {
    RedoRun::new_with_scale(
        consensus,
        consensus,
        KarlinParams {
            lambda: 0.267 / scale.factor,
            k,
            h: 0.14,
            alpha: 1.9,
            beta: -30.0,
        },
        k.glibc_ln(),
        (11, 1),
        (25.0, 0),
        QueryPssm::new(rows),
        PssmGapScratch::new(),
        scale,
    )
}

/// What psiblast's redo of a match reads (the PSSM is the query, the database's sequence the
/// subject).
fn psiblast_match(
    info: &PosMatrixInfo,
    length: i32,
    search_space: i64,
    expect: f64,
    link: Option<RedoLink>,
) -> RedoMatch<'_> {
    RedoMatch {
        info,
        stats: EvalueStats::new(None, search_space),
        expect_value: expect,
        query_length: length,
        rps_roles: false,
        matrix: ScoringMatrix::Blosum62,
        link,
    }
}

// psiblast `-comp_based_stats 0 -use_sw_tback` (`RedoScale::UNADJUSTED`): neither SEG nor the
// composition adjustment runs, whether or not the window's first alignment is near identical (the
// first HSP's score decides that test), so a stretch that SEG masks in the subject aligns with its
// own scores, the rows stay the search's and the HSPs carry no adjustment. With composition-based
// statistics the same subject is masked unless the first alignment is near identical, which
// changes the score: the masked stretch scores as X, and the subject's composition that adjusts the
// matrix leaves it out.
#[test]
fn psiblast_cbs0_skips_seg_and_the_adjustment() {
    let text = format!("{}QQQQQQQQQQQQQQ{}", &PROFILE[..36], &PROFILE[36..]);
    let consensus = encode(&text);
    let info = info_of(&consensus);
    let subject = encode(&format!("HRDYCWTENI{text}YCHWRDTN"));
    assert!(!crate::utils::seg::SegMasker::new(10, 1.8, 2.1)
        .mask_sequence(&subject)
        .is_empty());
    let n = consensus.len() as i32;
    let rows = blosum62_rows(&consensus);
    let self_score: i32 = consensus
        .iter()
        .map(|&q| crate::utils::matrix::standard_score(ScoringMatrix::Blosum62, q, q))
        .sum();
    let redo = |scale: RedoScale, first_score: i32| {
        let mut run = run_at_scale(&consensus, rows.clone(), info.gapped_k, scale);
        let (list, best_score, _) = psiblast_match(&info, n, 20_000, 1e-3, None)
            .redo_match_smith_waterman_pssm(
                &mut run,
                scale,
                &mut PssmSwScratch::new(),
                &mut BlastCompoHeap::new(500, 0.002),
                7,
                &[hsp((0, n), (10, 10 + n), first_score)],
                &subject,
            )
            .unwrap()
            .unwrap();
        (list, best_score, run.matrix.rows == rows)
    };
    for first_score in [1, 10_000] {
        let (list, best_score, rows_kept) = redo(RedoScale::UNADJUSTED, first_score);
        assert_eq!(
            (best_score, list.hsps[0].raw_score),
            (self_score, self_score)
        );
        assert_eq!((list.hsps[0].q_start, list.hsps[0].s_start), (1, 11));
        assert!(rows_kept);
        assert!(list.hsps.iter().all(|hsp| hsp.comp_adjustment_method == 0));
    }
    let (masked, masked_score, _) = redo(RedoScale::COMPO, 1);
    let (unmasked, unmasked_score, rows_kept) = redo(RedoScale::COMPO, 10_000);
    assert_ne!(masked_score, unmasked_score);
    assert!(!rows_kept);
    assert!(masked
        .hsps
        .iter()
        .chain(&unmasked.hsps)
        .all(|hsp| hsp.comp_adjustment_method == 1));
}

// psiblast `-sum_stats true -use_sw_tback`: the cutoff score of the first alignment's significance
// is scaled with the redo (`RedoLink::new`), and the evaluation links the Smith-Waterman
// alignments (`link_redone`: each HSP's e-value and set size are the link's), at both scales.
#[test]
fn psiblast_sum_stats_links_the_smith_waterman_alignments() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let n = consensus.len() as i32;
    let hsps = [
        hsp((0, n), (10, 10 + n), 300),
        hsp((0, n), (n + 24, 2 * n + 24), 250),
    ];
    for scale in [RedoScale::COMPO, RedoScale::UNADJUSTED] {
        let link = link_at(40, n, 20_000, scale);
        assert_eq!(link.cutoff_s, (40.0 * scale.factor) as i32);
        let matching = psiblast_match(&info, n, 20_000, 10.0, Some(link));
        let run = || run_at_scale(&consensus, blosum62_rows(&consensus), info.gapped_k, scale);
        let (list, _, best_evalue) = matching
            .redo_match_smith_waterman_pssm(
                &mut run(),
                scale,
                &mut PssmSwScratch::new(),
                &mut BlastCompoHeap::new(500, 0.002),
                7,
                &hsps,
                &subject,
            )
            .unwrap()
            .unwrap();
        let mut window_run = run();
        let alignments = matching
            .redo_one_match_smith_waterman(
                &mut window_run,
                scale,
                &mut PssmSwScratch::new(),
                &mut BlastCompoHeap::new(500, 0.002),
                7,
                &hsps,
                &subject,
            )
            .unwrap();
        let mut redone: Vec<Redone> = alignments
            .into_iter()
            .map(|align| Redone {
                align,
                e_value: 0.0,
                num: 1,
            })
            .collect();
        redone.sort_by(|a, b| score_compare(&a.align, &b.align));
        reap_contained::<SwRedo>(&mut redone);
        let linked =
            link_redone::<SwRedo>(&mut redone, &link, &window_run, subject.len() as i32).unwrap();
        assert_eq!(best_evalue, linked);
        assert_eq!(list.hsps.len(), redone.len());
        assert!(!list.hsps.is_empty());
        for (hsp, redone) in list.hsps.iter().zip(&redone) {
            assert_eq!((hsp.e_value, hsp.num), (redone.e_value, redone.num));
        }
    }
}

// A failed redo and one that NCBI never ends, at both scales: `PssmSwStep::redo` reads them into
// the batch's status (`SwRedoFailed`, `SwRedoEndless`). Profile row 0 against the subject's first
// letter decides (A against K: -1, W against W: 11 in BLOSUM62's rows and in their adjustment).
#[test]
fn psiblast_redo_fails_or_never_ends_at_both_scales() {
    let two = [hsp((0, 2), (0, 2), 11), hsp((0, 2), (0, 2), 11)];
    for scale in [RedoScale::COMPO, RedoScale::UNADJUSTED] {
        let outcome = |profile: &str, subject: &str| {
            let consensus = encode(profile);
            let info = info_of(&consensus);
            psiblast_match(&info, consensus.len() as i32, 1, 10.0, None)
                .redo_match_smith_waterman_pssm(
                    &mut run_at_scale(&consensus, blosum62_rows(&consensus), info.gapped_k, scale),
                    scale,
                    &mut PssmSwScratch::new(),
                    &mut BlastCompoHeap::new(500, 0.002),
                    0,
                    &two,
                    &encode(subject),
                )
                .map(|list| list.is_some())
        };
        assert_eq!(outcome("WCWC", "WCWC"), Err(SwMatchFailure::Endless));
        assert_eq!(outcome("AWCH", "KWCH"), Err(SwMatchFailure::Failed));
    }
}

/// A subject list of the redo's stream (`BlastpHspList`, 1-based starts as the search hands them
/// over) with one HSP per pair of query and subject ranges.
pub(in super::super) fn prelim_list(
    oid: u32,
    ranges: &[((i32, i32), (i32, i32))],
) -> BlastpHspList {
    BlastpHspList {
        oid,
        query_index: 0,
        hsps: ranges
            .iter()
            .map(|&(q, s)| BlastpHsp {
                identity: 0.0,
                length: 0,
                mismatch: 0,
                gapopen: 0,
                q_start: q.0 as usize + 1,
                q_end: q.1 as usize,
                s_start: s.0 as usize + 1,
                s_end: s.1 as usize,
                gapped_q_start: q.0,
                gapped_s_start: s.0,
                e_value: 1e-10,
                bit_score: 0.0,
                num_ident: 0,
                query_context: 0,
                query_frame: 0,
                subject_frame: 0,
                query_length: 0,
                q_idx: 0,
                s_idx: oid,
                raw_score: 11,
                gap_info: None,
                num_positives: 0,
                comp_adjustment_method: 0,
                num: 1,
                seqalign_ends_from_ops: false,
                engine_uncounted: false,
            })
            .collect(),
        best_evalue: 1e-10,
    }
}

// psiblast's redo loop with `-use_sw_tback` (`PssmSwRedo::run`, CBS 0): the batch's
// status is that of its last redone match. Subject 0 fails (two HSPs, A against K first), subject
// 1 is redone (one HSP: the loop stops after the first alignment), subject 2 never ends (two HSPs,
// A against A first). A failed match before a redone one leaves the redone one's list; a failed
// last match fails the batch (`on_batch_failed`), unless the query's end clears the status (a
// later list that the fetch excludes, `on_query_done`, which hears the position of the last match
// whose redo set the status); a match whose redo never ends is refused at its position, with its
// subject (`on_endless`).
#[test]
fn psiblast_loop_keeps_the_last_matchs_status() {
    let consensus = encode("AWCH");
    let rows = blosum62_rows(&consensus);
    let pssm = QueryPssm::new(rows);
    let info = info_of(&consensus);
    let context = QueryContext {
        q_idx: 0,
        frame: 0,
        aa_seq: [vec![0], consensus.clone(), vec![0]].concat().into(),
        aa_seq_nomask: None,
        aa_len: consensus.len(),
        orig_len: consensus.len(),
        frame_base: 0,
        is_valid: true,
        karlin_params: KarlinParams::default(),
    };
    let subjects: Vec<EncodedProtein> = ["KWCH", "AWCH", "AWCH"]
        .iter()
        .map(|text| EncodedProtein {
            aa_seq: [vec![0], encode(text), vec![0]].concat(),
            aa_len: text.len(),
        })
        .collect();
    let karlin = KarlinParams {
        lambda: 0.267,
        k: 0.041,
        h: 0.14,
        alpha: 1.9,
        beta: -30.0,
    };
    let two = [((0, 4), (0, 4)), ((0, 4), (0, 4))];
    let one = [((0, 4), (0, 4))];
    let run_at = |lists: Vec<BlastpHspList>, clear_at_end: bool, lambda: f64, expect_value: f64| {
        let karlin = KarlinParams { lambda, ..karlin };
        let heard = std::cell::RefCell::new(Vec::new());
        let on_query_done =
            |position: Option<usize>, _: &[BlastCompoHeap], status: &mut SwBatchStatus| {
                heard.borrow_mut().push(format!("done {position:?}"));
                if clear_at_end {
                    status.excluded_at_fetch();
                }
            };
        let on_batch_failed = |_: &[BlastCompoHeap]| anyhow::anyhow!("failed");
        let on_endless = |_: &[BlastCompoHeap], position: usize, oid: u32| {
            anyhow::anyhow!("endless at {position} of {oid}")
        };
        let on_list_without_hsps = |_: &[BlastCompoHeap]| anyhow::anyhow!("list without HSPs");
        let count = lists.len();
        let mut preliminary = vec![Some(BlastpHitList {
            hsplist_count: count,
            hsplist_max: count,
            worst_evalue: f64::MAX,
            low_score: 0,
            heapified: false,
            hsplist_array: lists,
            hsplist_current: 0,
            num_hits: 0,
        })];
        let mut compact: Vec<Option<BlastpHitList<XPrelimHsp>>> = vec![None];
        let result = PssmSwRedo {
            redo: PssmRedo1 {
                pssm: &pssm,
                info: &info,
                context: &context,
                subjects: XRedoSubjects::Encoded(&subjects),
                gap_open: 11,
                gap_extend: 1,
                matrix: ScoringMatrix::Blosum62,
                karlin: &karlin,
                x_drop_final: 0,
                x_drop_final_bits: 25.0,
                stats: EvalueStats::new(None, 1),
                expect_value,
                hitlist_size: 500,
                inclusion_ethresh: 0.002,
                link: None,
            },
            scale: RedoScale::UNADJUSTED,
            sw: PssmSwOptions {
                on_query_done: &on_query_done,
                on_batch_failed: &on_batch_failed,
                on_endless: &on_endless,
                on_list_without_hsps: &on_list_without_hsps,
            },
            redone: &|_: &[BlastCompoHeap]| Ok(()),
        }
        .run(&mut preliminary, &mut compact, Stop::NONE)
        .map(|lists| {
            lists[0].as_ref().map_or(Vec::new(), |list| {
                list.hsplist_array.iter().map(|list| list.oid).collect()
            })
        })
        .map_err(|error| error.to_string());
        (result, heard.into_inner())
    };
    let run =
        |lists: Vec<BlastpHspList>, clear_at_end: bool| run_at(lists, clear_at_end, 0.267, 10.0);
    assert_eq!(
        run(vec![prelim_list(0, &two), prelim_list(1, &one)], false),
        (Ok(vec![1]), vec!["done Some(1)".to_string()])
    );
    assert_eq!(
        run(vec![prelim_list(1, &one), prelim_list(0, &two)], false),
        (Err("failed".to_string()), vec!["done Some(1)".to_string()])
    );
    assert_eq!(
        run(vec![prelim_list(1, &one), prelim_list(0, &two)], true),
        (Ok(vec![1]), vec!["done Some(1)".to_string()])
    );
    assert_eq!(
        run(vec![prelim_list(0, &two), prelim_list(2, &two)], false),
        (Err("endless at 1 of 2".to_string()), Vec::new())
    );
    // A Lambda of NaN fails the first alignment's test (its e-value is NaN): the match keeps no
    // alignment. Under an `-evalue` of DBL_MAX or an infinite one NCBI puts the empty list into
    // the heap and its clean-up crashes on it at the round's end with status 0
    // (`on_list_without_hsps`); under another `-evalue` the list is dropped.
    let without_hsps = (
        Err("list without HSPs".to_string()),
        vec!["done Some(0)".to_string()],
    );
    for expect_value in [f64::INFINITY, f64::MAX] {
        assert_eq!(
            run_at(vec![prelim_list(1, &one)], false, f64::NAN, expect_value),
            without_hsps
        );
    }
    assert_eq!(
        run_at(vec![prelim_list(1, &one)], false, f64::NAN, 1000.0),
        (Ok(Vec::new()), vec!["done Some(0)".to_string()])
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3775-3790
// The batch's end (`PssmSwStep::batch_done`): a failed status is the batch's error
// (`on_batch_failed`; NCBI's traceback fails before its clean-up reads a list), even where a heap
// still holds a list without HSPs; with status 0 that list is the refusal (`on_list_without_hsps`,
// the clean-up's crash).
#[test]
fn a_failed_status_comes_before_the_list_without_hsps() {
    let on_query_done = |_: Option<usize>, _: &[BlastCompoHeap], _: &mut SwBatchStatus| {};
    let on_batch_failed = |_: &[BlastCompoHeap]| anyhow::anyhow!("failed");
    let on_endless = |_: &[BlastCompoHeap], position: usize, oid: u32| {
        anyhow::anyhow!("endless at {position} of {oid}")
    };
    let on_list_without_hsps = |_: &[BlastCompoHeap]| anyhow::anyhow!("list without HSPs");
    let options = PssmSwOptions {
        on_query_done: &on_query_done,
        on_batch_failed: &on_batch_failed,
        on_endless: &on_endless,
        on_list_without_hsps: &on_list_without_hsps,
    };
    let mut heap = BlastCompoHeap::new(500, 0.002);
    heap.insert(
        BlastpHspList {
            oid: 1,
            query_index: 0,
            hsps: Vec::new(),
            best_evalue: f64::MAX,
        },
        f64::MAX,
        0,
        1,
    );
    let heaps = [heap];
    assert!(heaps[0].holds_list_without_hsps());
    let batch_done = |failed: bool| {
        let mut step = PssmSwStep::new(&options, RedoScale::UNADJUSTED);
        if failed {
            let redone = step.status.redone::<()>(Err(SwRedoFailed.into()), || {
                unreachable!("a failed redo is not endless")
            });
            assert!(matches!(redone, Ok(None)));
        }
        step.batch_done(&heaps).map_err(|error| error.to_string())
    };
    assert_eq!(batch_done(true), Err("failed".to_string()));
    assert_eq!(batch_done(false), Err("list without HSPs".to_string()));
}

// A match whose Smith-Waterman redo keeps no alignment (here a full heap that wants none: the
// first alignment fails `BlastCompo_HeapWouldInsert`) hands NCBI's empty list to the heap where
// its best e-value DBL_MAX passes `-evalue` (DBL_MAX or an infinite one), with the best score 0;
// not under another `-evalue`, and not in RPS-BLAST's traceback (no sequence source).
#[test]
fn a_match_without_alignments_gives_the_empty_list_where_dbl_max_passes() {
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let subject = two_copies();
    let n = consensus.len() as i32;
    let hsps = [
        hsp((0, n), (10, 10 + n), 300),
        hsp((0, n), (n + 24, 2 * n + 24), 250),
    ];
    let redone = |expect: f64, rps_roles: bool| {
        let mut full = BlastCompoHeap::new(1, 0.0);
        full.insert(
            BlastpHspList {
                oid: 1,
                query_index: 0,
                hsps: Vec::new(),
                best_evalue: 1e-300,
            },
            1e-300,
            i32::MAX,
            1,
        );
        let mut run = run_of(&consensus);
        RedoMatch {
            rps_roles,
            ..redo_match(&info, consensus.len(), 20_000, expect)
        }
        .redo_match_smith_waterman(
            &mut run,
            &mut PssmSwScratch::new(),
            &mut full,
            7,
            &hsps,
            &subject,
        )
        .unwrap()
        .map(|(list, score, evalue)| (list.oid, list.hsps.len(), list.best_evalue, score, evalue))
    };
    let empty = Some((7, 0, f64::MAX, 0, f64::MAX));
    assert_eq!(redone(f64::INFINITY, false), empty);
    assert_eq!(redone(f64::MAX, false), empty);
    assert_eq!(redone(1e300, false), None);
    assert_eq!(redone(f64::NAN, false), None);
    assert_eq!(redone(f64::INFINITY, true), None);
}

// PS8a-5: the range of a protein subject (`subject_range`) holds its letters between two 0 bytes,
// masked by SEG where the subject may be biased, as NCBI's range of each pass; a later pass
// rebuilds it in the same buffer (`redo_one_match` gives it back to the pool at the end).
#[test]
fn the_protein_range_is_rebuilt_in_its_buffer() {
    use super::super::{Align, XDropRedo};
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let biased = low_complexity_between();
    let intervals = crate::utils::seg::SegMasker::new(10, 1.8, 2.1).mask_sequence(&biased);
    assert!(!intervals.is_empty());
    let mut masked = biased.clone();
    for interval in &intervals {
        masked[interval.start..interval.end].fill(aa_char_to_ncbistdaa(b'X'));
    }
    let between = |letters: &[u8]| [&[0u8][..], letters, &[0u8][..]].concat();
    let matching = redo_match(&info, consensus.len(), 20_000, 10.0);
    let run = run_of(&consensus);
    let window = Align::incoming::<XDropRedo>(&hsp((0, 30), (10, 40), 90));
    let mut data = Vec::new();
    let mut maybe_biased = true;
    matching.subject_range(&run, &biased, &window, false, &mut maybe_biased, &mut data);
    assert_eq!(data, between(&masked));
    assert!(maybe_biased);
    let buffer = data.as_ptr();
    matching.subject_range(&run, &biased, &window, false, &mut maybe_biased, &mut data);
    assert_eq!(data, between(&masked));
    assert_eq!(data.as_ptr(), buffer);
    // A subject that SEG did not mask before is not masked again.
    maybe_biased = false;
    matching.subject_range(&run, &biased, &window, false, &mut maybe_biased, &mut data);
    assert_eq!(data, between(&biased));
    assert_eq!(data.as_ptr(), buffer);
}

// PS8a-5: where the window's first alignment may be near identical, the test reads the range
// (`std::mem::take` into NCBI's range type) and gives the same buffer back: a near-identical
// alignment leaves the letters unmasked and `subject_maybe_biased` as it was; any other alignment
// is masked by SEG, as `subject_range` masks without the test.
#[test]
fn the_near_identical_test_reads_the_range_and_gives_its_buffer_back() {
    use super::super::{Align, XDropRedo};
    let text = format!("{}QQQQQQQQQQQQQQ{}", &PROFILE[..36], &PROFILE[36..]);
    let consensus = encode(&text);
    let info = info_of(&consensus);
    let subject = encode(&format!("HRDYCWTENI{text}YCHWRDTN"));
    let intervals = crate::utils::seg::SegMasker::new(10, 1.8, 2.1).mask_sequence(&subject);
    assert!(!intervals.is_empty());
    let mut masked = subject.clone();
    for interval in &intervals {
        masked[interval.start..interval.end].fill(aa_char_to_ncbistdaa(b'X'));
    }
    let between = |letters: &[u8]| [&[0u8][..], letters, &[0u8][..]].concat();
    let n = consensus.len() as i32;
    let matching = redo_match(&info, consensus.len(), 20_000, 10.0);
    let run = run_of(&consensus);
    let mut data = Vec::new();
    let mut maybe_biased = true;
    let identical = Align::incoming::<XDropRedo>(&hsp((0, n), (10, 10 + n), 300));
    matching.subject_range(
        &run,
        &subject,
        &identical,
        true,
        &mut maybe_biased,
        &mut data,
    );
    assert_eq!(data, between(&subject));
    assert!(maybe_biased);
    let buffer = data.as_ptr();
    // The query's first 30 letters over the subject's stretch of Q: not near identical, so SEG
    // masks the range.
    let other = Align::incoming::<XDropRedo>(&hsp((0, 30), (40, 70), 300));
    matching.subject_range(&run, &subject, &other, true, &mut maybe_biased, &mut data);
    assert_eq!(data, between(&masked));
    assert!(maybe_biased);
    assert_eq!(data.as_ptr(), buffer);
    matching.subject_range(
        &run,
        &subject,
        &identical,
        true,
        &mut maybe_biased,
        &mut data,
    );
    assert_eq!(data, between(&subject));
    assert_eq!(data.as_ptr(), buffer);
}

// PS8a-5: the Smith-Waterman redo builds the subject's range in its window
// (`range_between_sentinels`). A window of `X_MAPPED_FROM` bytes or more (a long subject's, from
// the pool or mapped) goes back to the pool when the match is done, whether the match made
// alignments, its range has no true amino acid (the early return), or the search has no
// composition-based statistics; a shorter window stays for the next match.
#[test]
fn the_windows_long_buffer_goes_back_to_the_pool_after_each_match() {
    use crate::utils::x_mapped::{x_pool_idle_bytes, X_BYTES, X_MAPPED_ALLOCATOR, X_MAPPED_BYTES};
    let consensus = encode(PROFILE);
    let info = info_of(&consensus);
    let n = consensus.len() as i32;
    let rows = blosum62_rows(&consensus);
    let letters = two_copies();
    let all_x = vec![aa_char_to_ncbistdaa(b'X'); letters.len()];
    for (scale, subject, aligned) in [
        (RedoScale::COMPO, &letters, true),
        (RedoScale::COMPO, &all_x, false),
        (RedoScale::UNADJUSTED, &letters, true),
    ] {
        let redo = |sw: &mut PssmSwScratch| {
            let mut run = run_at_scale(&consensus, rows.clone(), info.gapped_k, scale);
            psiblast_match(&info, n, 20_000, 10.0, None)
                .redo_match_smith_waterman_pssm(
                    &mut run,
                    scale,
                    sw,
                    &mut BlastCompoHeap::new(500, 0.002),
                    7,
                    &[hsp((0, n), (10, 10 + n), 300)],
                    subject,
                )
                .unwrap()
                .is_some()
        };
        let mut sw = PssmSwScratch::new();
        assert_eq!(redo(&mut sw), aligned);
        assert_eq!(sw.window.len(), subject.len() + 2);
        let kept = sw.window.as_ptr();
        assert_eq!(redo(&mut sw), aligned);
        assert_eq!(sw.window.as_ptr(), kept);
        // Retry briefly in case a parallel test took the buffer from `X_BYTES` in between.
        let mut entered_pool = false;
        for _ in 0..3 {
            let mut sw = PssmSwScratch::new();
            sw.window = Vec::with_capacity(X_MAPPED_BYTES);
            let addr = sw.window.as_ptr() as usize;
            assert_eq!(redo(&mut sw), aligned);
            assert_eq!(sw.window.capacity() == 0, X_MAPPED_ALLOCATOR);
            entered_pool = !X_MAPPED_ALLOCATOR
                || x_pool_idle_bytes() < subject.len() + 2
                || X_BYTES.contains_idle(addr);
            if entered_pool {
                break;
            }
        }
        assert!(entered_pool, "a long window must reach X_BYTES's idle list");
    }
}
