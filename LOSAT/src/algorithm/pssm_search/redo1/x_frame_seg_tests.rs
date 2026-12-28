//! Tests of LOSAT_X_RPSSEGONCE: a window's copy holds `frame_range`'s bytes wherever the redo
//! reads them, and the readers (composition, X-drop redo, Smith-Waterman redo) give the same on
//! either; one SEG run stands for all windows of a frame.

use super::super::frame_tests::{encode, hsp, run_of};
use super::super::{redo_window_alignment, window_composition};
use super::*;
use crate::algorithm::pssm_search::gapalign::pssm_sw_xdrop_traceback;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::core::blast_util::BLASTAA_SIZE;
use crate::core::composition_adjustment::adjust_scores::BlastAminoAcidComposition;
use crate::core::composition_adjustment::compo_scale::FrameRedo;
use crate::core::composition_adjustment::redo_alignment::EMatrixAdjustRule;
use crate::core::composition_adjustment::smith_waterman::{
    smith_waterman_redo_window, SwRedoScratch, SwSignificance, SwWindow, SwWindowRedo,
};

const FRAMES: [i32; 6] = [1, 2, 3, -1, -2, -3];

/// A small LCG, enough to vary the draws.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> u32 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 33) as u32
    }

    /// A value in `lo..=hi`.
    fn range(&mut self, lo: i32, hi: i32) -> i32 {
        lo + (self.next() % (hi - lo + 1) as u32) as i32
    }

    /// `length` letters below `letters`, in runs of random letters and of one or two letters.
    fn letters(&mut self, length: usize, letters: i32) -> Vec<u8> {
        let mut made = Vec::with_capacity(length + 40);
        while made.len() < length {
            let of_two = [self.range(0, letters - 1), self.range(0, letters - 1)];
            let simple = self.next().is_multiple_of(3);
            for _ in 0..self.range(1, 40) {
                let letter = if simple {
                    of_two[(self.next() % 2) as usize]
                } else {
                    self.range(0, letters - 1)
                };
                made.push(letter as u8);
            }
        }
        made.truncate(length);
        made
    }

    /// The HSPs of a window of `frame`, inside the `bytes` letters of NCBI's buffer, and the
    /// window: up to 200 letters around them, its end not past the frame's `letters`.
    fn window(
        &mut self,
        frame: i32,
        letters: i32,
        bytes: i32,
    ) -> (SubjectWindow, Vec<BlastpPreliminaryHsp>) {
        // Mostly in the frame, else anywhere (`-strand plus|minus`: frames of twice the letters
        // that NCBI's arithmetic gives them).
        let last = if letters > 0 && !self.next().is_multiple_of(4) {
            letters
        } else {
            bytes
        };
        let hsps: Vec<_> = (0..self.range(1, 3))
            .map(|_| {
                let start = self.range(0, last - 1);
                let end = self.range(start + 1, last);
                let mut hsp = hsp(frame, (start, end), self.range(1, 60));
                hsp.gapped_subject_start = self.range(start, end - 1);
                hsp
            })
            .collect();
        let border = [0, 3, 200][(self.next() % 3) as usize];
        let start = hsps.iter().map(|hsp| hsp.subject_start).min().unwrap();
        let end = hsps.iter().map(|hsp| hsp.subject_end).max().unwrap();
        let window = SubjectWindow {
            begin: (start - border).max(0),
            end: (end + border).min(letters),
            frame,
        };
        (window, hsps)
    }
}

/// What a redone alignment holds.
fn parts(align: &Align) -> impl PartialEq + std::fmt::Debug {
    (
        (align.score, align.frame, align.edit_script.clone()),
        (align.query_start, align.query_end),
        (align.match_start, align.match_end),
    )
}

/// The reads of the redo on `data`, a window's letters after its zero byte: the composition around
/// each alignment, the X-drop redo and, where the window has letters, the Smith-Waterman rounds.
#[allow(clippy::type_complexity)]
fn read_by_the_redo(
    run: &mut RedoRun<'_>,
    window: SubjectWindow,
    hsps: &[BlastpPreliminaryHsp],
    data: &[u8],
) -> (
    Vec<(BlastAminoAcidComposition, Align)>,
    Option<SwWindowRedo>,
) {
    let redone = hsps
        .iter()
        .map(|hsp| {
            let align = Align::incoming::<FrameRedo>(hsp);
            let composition = window_composition::<FrameRedo>(data, window, &align);
            let rule = EMatrixAdjustRule::CompoScaleOldMatrix;
            let redone = redo_window_alignment(run, hsp, rule, data, window);
            (composition, redone)
        })
        .collect();
    let rows = &run.matrix.rows;
    let sw = (window.end > window.begin).then(|| {
        let letters = SwWindow {
            subject_from_sentinel: data,
            subject_length: (window.end - window.begin) as usize,
            query_length: rows.len(),
            rows: |pos| &rows[pos],
            gap_open: run.gap_open,
            gap_extend: run.gap_extend,
            hspcnt: hsps.len(),
        };
        let mut rounds = SwRedoScratch::<()>::new().rounds;
        smith_waterman_redo_window(
            &letters,
            SwSignificance::CutoffScore(40),
            true,
            |_, _| true,
            |query, span, score| {
                pssm_sw_xdrop_traceback(
                    &run.matrix,
                    data,
                    query,
                    span,
                    run.gap_open,
                    run.gap_extend,
                    run.x_dropoff,
                    score,
                    &mut run.scratch,
                )
            },
            &mut rounds,
        )
    });
    (redone, sw)
}

fn same_reads(
    a: &(
        Vec<(BlastAminoAcidComposition, Align)>,
        Option<SwWindowRedo>,
    ),
    b: &(
        Vec<(BlastAminoAcidComposition, Align)>,
        Option<SwWindowRedo>,
    ),
) -> bool {
    a.1 == b.1
        && a.0.len() == b.0.len()
        && a.0
            .iter()
            .zip(&b.0)
            .all(|(a, b)| a.0 == b.0 && parts(&a.1) == parts(&b.1))
}

// blast_kappa.c:1597-1643 (cited at `frame_range`): the default's copy of a window is
// `frame_range`'s from the zero byte before the window to the last letter that a reader asks for,
// with the same answer whether the subject may be biased, on six-frame and three-frame buffers of
// 1 to 1,200 bytes, for windows at both ends of the frame and windows that end before they begin,
// near identical or not. The readers give on the copy what they give on the whole buffer, also
// where every letter after the copy is one that scores above all others: they read none of them.
#[test]
fn a_windows_copy_is_the_frame_ranges_wherever_the_redo_reads() {
    let mut draws = Draws(20_261_229);
    let (mut masked, mut unmasked, mut identical, mut backward, mut past_the_frame) =
        (0, 0, 0, 0, 0);
    let mut shorter_changes = 0;
    for case in 0..900 {
        let length = if case < 400 {
            case + 1
        } else {
            draws.range(401, 1200) as usize
        };
        let subject = draws.letters(length, 28);
        for frame in FRAMES {
            let letters = frame_letters_in_buffer(&subject, frame);
            // One memo for all windows of the frame, as the query batch keeps it.
            let seg = FrameSeg::default();
            for _ in 0..3 {
                let (window, hsps) = draws.window(frame, letters.len() as i32, length as i32);
                let align = Align::incoming::<FrameRedo>(&hsps[0]);
                let begin = window.begin as usize;
                // The profile: the first alignment's letters, or others.
                let span = align.match_start as usize..align.match_end as usize;
                let consensus: Vec<u8> = if draws.next().is_multiple_of(2) {
                    span.map(|i| letters.get(i).copied().unwrap_or(0)).collect()
                } else {
                    draws.letters(span.len(), 28)
                };
                let mut run = run_of(&consensus);
                run.matrix = QueryPssm::new(
                    consensus
                        .iter()
                        .map(|_| {
                            let mut row = [0; BLASTAA_SIZE];
                            row.fill_with(|| 32 * draws.range(-3, 4));
                            row[usize::from(ncbistdaa::W)] = 32 * 12;
                            row
                        })
                        .collect(),
                );
                for (near_identical, may_be_biased) in
                    [(false, true), (true, true), (false, false), (true, false)]
                {
                    let mut biased = may_be_biased;
                    let whole = frame_range::<FrameRedo>(
                        &run,
                        &subject,
                        window,
                        &align,
                        near_identical,
                        &mut biased,
                    );
                    let whole = &whole[begin..];
                    let mut copy_biased = may_be_biased;
                    let end = letters_end(window, hsps.iter());
                    let copy = window_range(
                        &run,
                        WindowFrame {
                            letters,
                            buffer_length: length,
                            seg: &seg,
                        },
                        window,
                        end,
                        &align,
                        near_identical,
                        &mut copy_biased,
                    );
                    assert_eq!(copy.len(), 1 + end.min(length + 1) - begin);
                    assert_eq!(copy, whole[..copy.len()], "{window:?} {hsps:?}");
                    assert_eq!(copy_biased, biased);
                    if !may_be_biased {
                        continue;
                    }
                    if near_identical {
                        let text = &letters[begin.min(letters.len())..];
                        let text = &text[..text.len().min(copy.len() - 1)];
                        identical += u32::from(biased && copy[1..].starts_with(text));
                        continue;
                    }
                    *(if biased { &mut masked } else { &mut unmasked }) += 1;
                    backward += u32::from(window.end < window.begin);
                    past_the_frame += u32::from(end > letters.len());

                    let want = read_by_the_redo(&mut run, window, &hsps, whole);
                    let got = read_by_the_redo(&mut run, window, &hsps, &copy);
                    assert!(same_reads(&got, &want), "{window:?} {hsps:?}");
                    let mut poisoned = whole.to_vec();
                    poisoned[copy.len()..].fill(ncbistdaa::W);
                    poisoned.resize(whole.len() + 8, ncbistdaa::W);
                    let got = read_by_the_redo(&mut run, window, &hsps, &poisoned);
                    assert!(
                        same_reads(&got, &want),
                        "read past the copy: {window:?} {hsps:?}"
                    );
                    // The comparison sees a letter that is missing: the X-drop redo without the
                    // window's last letter.
                    if window.end > window.begin {
                        let short = &copy[..(window.end - window.begin) as usize];
                        shorter_changes +=
                            u32::from(hsps.iter().zip(&want.0).any(|(hsp, want)| {
                                let rule = EMatrixAdjustRule::CompoScaleOldMatrix;
                                let redone =
                                    redo_window_alignment(&mut run, hsp, rule, short, window);
                                parts(&redone) != parts(&want.1)
                            }));
                    }
                }
            }
        }
    }
    for reached in [
        masked,
        unmasked,
        identical,
        backward,
        past_the_frame,
        shorter_changes,
    ] {
        assert!(
            reached > 100,
            "{masked} {unmasked} {identical} {backward} {past_the_frame} {shorter_changes}"
        );
    }
}

// The six frames of a both-strand buffer and their letters: every frame has its own place, which
// `FrameSubject::frames`, by context, shares.
#[test]
fn the_frames_places_are_the_contexts() {
    for (context, frame) in FRAMES.into_iter().enumerate() {
        assert_eq!(get_seq_frame(frame) as usize, context);
        assert_eq!(crate::core::blast_util::frame_to_context(frame), context);
    }
}

// blast_seg.c (`SegParametersNewAa`, the alphabet of 20 letters): a volume of 26 columns reads O
// and J as X (`mask_unsupported_letters`), all three outside SEG's alphabet, so the intervals of
// one reading are those of the other.
#[test]
fn seg_finds_the_same_with_o_and_j_as_x() {
    let mut draws = Draws(7);
    let mut found = 0;
    for _ in 0..3_000 {
        let length = draws.range(0, 300) as usize;
        let mut letters = draws.letters(length, 28);
        for letter in &mut letters {
            // One letter in eight O or J, one X.
            match draws.next() % 8 {
                0 => *letter = 26 + (draws.next() % 2) as u8,
                1 => *letter = ncbistdaa::X,
                _ => {}
            }
        }
        let read: Vec<u8> = letters
            .iter()
            .map(|&letter| if letter >= 26 { ncbistdaa::X } else { letter })
            .collect();
        let (whole, masked) = (FrameSeg::default(), FrameSeg::default());
        assert_eq!(whole.of(&letters), masked.of(&read));
        found += whole.of(&letters).len();
    }
    assert!(found > 1_000, "{found} intervals");
}

// `s_DoSegSequenceData`: the memo's intervals mask the letters that SEG's do, in order and apart,
// and are empty where SEG's are; SEG runs once for the frame, whatever asks later.
#[test]
fn a_frames_intervals_are_the_union_of_segs() {
    let mut draws = Draws(11);
    for _ in 0..2_000 {
        let length = draws.range(0, 400) as usize;
        let letters = draws.letters(length, 28);
        let intervals = SegMasker::new(10, 1.8, 2.1).mask_sequence(&letters);
        let mut want = letters.clone();
        for interval in &intervals {
            want[interval.start..interval.end].fill(ncbistdaa::X);
        }
        let seg = FrameSeg::default();
        let kept = seg.of(&letters);
        let mut got = letters.clone();
        for interval in kept {
            got[interval.start..interval.end].fill(ncbistdaa::X);
        }
        assert_eq!(got, want);
        assert_eq!(kept.is_empty(), intervals.is_empty());
        assert!(kept.windows(2).all(|pair| pair[0].end < pair[1].start));
        assert_eq!(seg.of(&encode("AAAAAAAAAAAAAAAAAAAAAAAA")), kept);
    }
}
