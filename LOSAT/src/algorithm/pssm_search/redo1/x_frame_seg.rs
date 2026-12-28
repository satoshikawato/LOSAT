//! LOSAT_X_RPSSEGONCE (speed, default on): the letters of a window of a translated subject
//! (rpstblastn's query) for the redo. NCBI copies the whole frame and runs SEG on it for each
//! window of each profile that hits the frame (`s_SequenceGetProteinRange`; `frame_range`, which
//! `LOSAT_X_RPSSEGONCE=0` runs). Here SEG runs once for each frame of a query, over all profiles
//! and volumes ([`FrameSeg`]), and a window copies the letters that the redo reads
//! ([`window_range`]).

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::OnceLock;

use super::{frame_letters_in_buffer, frame_range, Align, RedoRun, SubjectWindow};
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::core::composition_adjustment::compo_scale::RedoInstance;
use crate::core::composition_adjustment::redo_alignment::{get_seq_frame, BlastCompoSequenceData};
use crate::utils::dust::MaskedInterval;
use crate::utils::matrix::ncbistdaa;
use crate::utils::seg::SegMasker;

/// LOSAT_X_RPSSEGONCE: a strict-set switch (`utils/xswitch.rs`), read once per process.
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_RPSSEGONCE"))
}

/// The SEG intervals ("S 10 1.8 2.1") of one frame of a translated subject, found when a window
/// of the frame first asks for them.
///
/// The key is the frame's place in the translation buffer (`get_seq_frame`), so that the letters
/// are the same at every call but for the database's alphabet: a volume of 26 columns reads O and
/// J as X (`rps_search::volumes::mask_unsupported_letters`). SEG counts O, J and X alike, as
/// letters outside its alphabet of 20 (`SegAlpha::aa20alpha_std`), so the intervals of either
/// reading are those of the other.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1435-1446
#[derive(Debug, Default)]
pub(crate) struct FrameSeg(OnceLock<Box<[MaskedInterval]>>);

impl FrameSeg {
    /// One for each of `contexts` contexts.
    pub(crate) fn for_contexts(contexts: usize) -> Vec<Self> {
        std::iter::repeat_with(Self::default)
            .take(contexts)
            .collect()
    }

    /// The intervals of the frame's letters `letters`, by start and apart from each other: their
    /// union is that of SEG's intervals, and they are empty when SEG's are.
    pub(super) fn of(&self, letters: &[u8]) -> &[MaskedInterval] {
        self.0.get_or_init(|| {
            count(&SEG_RUNS);
            let mut intervals = SegMasker::new(10, 1.8, 2.1).mask_sequence(letters);
            intervals.sort_unstable_by_key(|interval| interval.start);
            intervals.dedup_by(|next, kept| {
                let joined = next.start <= kept.end;
                if joined {
                    kept.end = kept.end.max(next.end);
                }
                joined
            });
            intervals.into_boxed_slice()
        })
    }
}

/// A window's letters as the redo reads them (`WindowLetters::bytes`).
#[derive(Default)]
pub(super) struct WindowLetters {
    buffer: Vec<u8>,
    /// The byte before the window's first letter.
    sentinel: usize,
}

impl WindowLetters {
    /// The zero byte before the window, then the window's letters and at least the one after them
    /// (NCBI's `seqData->data` after the fit, from its byte -1).
    pub(super) fn bytes(&self) -> &[u8] {
        &self.buffer[self.sentinel..]
    }
}

/// `s_SequenceGetProteinRange` of a translated subject for the window `window` with the
/// alignments `hsps`, `window_align` its first: `window_range` with the frame's intervals in
/// `segs`, or with `LOSAT_X_RPSSEGONCE=0` `frame_range`.
#[allow(clippy::too_many_arguments)]
pub(super) fn window_letters<'h, C: RedoInstance>(
    run: &RedoRun<'_>,
    subject: &[u8],
    segs: &[FrameSeg],
    window: SubjectWindow,
    hsps: impl Iterator<Item = &'h BlastpPreliminaryHsp>,
    window_align: &Align,
    near_identical: bool,
    subject_maybe_biased: &mut bool,
) -> WindowLetters {
    if !on() {
        return WindowLetters {
            buffer: frame_range::<C>(
                run,
                subject,
                window,
                window_align,
                near_identical,
                subject_maybe_biased,
            ),
            sentinel: window.begin as usize,
        };
    }
    count(&WINDOW_COPIES);
    let frame = WindowFrame {
        letters: frame_letters_in_buffer(subject, window_align.frame),
        buffer_length: subject.len(),
        seg: &segs[get_seq_frame(window_align.frame) as usize],
    };
    WindowLetters {
        buffer: window_range(
            run,
            frame,
            window,
            letters_end(window, hsps),
            window_align,
            near_identical,
            subject_maybe_biased,
        ),
        sentinel: 0,
    }
}

/// The frame of a window: its letters in the translation buffer, the length of that buffer and
/// the frame's SEG intervals.
#[derive(Clone, Copy)]
pub(super) struct WindowFrame<'a> {
    pub(super) letters: &'a [u8],
    pub(super) buffer_length: usize,
    pub(super) seg: &'a FrameSeg,
}

/// The end of the frame's letters that the redo of the window `window` with the alignments
/// `hsps` reads, from `window.begin`:
/// - the near-identical test reads the first alignment's letters (`near_identical_ends`);
/// - the composition reads the window's letters, and an alignment's where the window ends before
///   it (`window_composition`);
/// - the X-drop extension to the left reads up to the gapped start, the one to the right up to
///   one letter past the window (`B[N + 1]` of `ALIGN_EX`);
/// - the Smith-Waterman scans read the window's letters, their X-drop pass one letter more.
pub(super) fn letters_end<'h>(
    window: SubjectWindow,
    hsps: impl Iterator<Item = &'h BlastpPreliminaryHsp>,
) -> usize {
    let last = hsps.fold(window.end, |last, hsp| {
        last.max(hsp.subject_end).max(hsp.gapped_subject_start + 1)
    });
    last as usize + 1
}

/// `frame_range`'s bytes from the zero byte before the window `window` to the letter before `end`
/// (`letters_end`; at most the last byte of NCBI's buffer): the window's part of the frame
/// `frame`, zeros after the frame's letters, masked with the frame's intervals (`FrameSeg::of`)
/// unless the window's first alignment `window_align` is near identical.
/// `subject_maybe_biased` becomes whether SEG masked anything in the whole frame, as NCBI's.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1597-1643
pub(super) fn window_range(
    run: &RedoRun<'_>,
    frame: WindowFrame<'_>,
    window: SubjectWindow,
    end: usize,
    window_align: &Align,
    near_identical: bool,
    subject_maybe_biased: &mut bool,
) -> Vec<u8> {
    let begin = window.begin as usize;
    // NCBI's buffer holds `buffer_length + 1` bytes from the frame's first letter on.
    let end = end.min(frame.buffer_length + 1);
    let length = end.saturating_sub(begin);
    let mut buffer = Vec::with_capacity(1 + length);
    buffer.push(0);
    if let Some(letters) = frame.letters.get(begin..end.min(frame.letters.len())) {
        buffer.extend_from_slice(letters);
    }
    buffer.resize(1 + length, 0);
    if *subject_maybe_biased {
        let data = BlastCompoSequenceData {
            buffer,
            data_offset: 1,
            length: length as i32,
        };
        let test_identical = near_identical && {
            let mut align = window_align.compo(None);
            align.match_start -= window.begin;
            align.match_end -= window.begin;
            run.near_identical(&data, &align)
        };
        buffer = data.buffer;
        if !test_identical {
            let intervals = frame.seg.of(frame.letters);
            *subject_maybe_biased = !intervals.is_empty();
            let first = intervals.partition_point(|interval| interval.end <= begin);
            for interval in intervals[first..].iter().take_while(|i| i.start < end) {
                let masked = interval.start.max(begin) - begin..interval.end.min(end) - begin;
                buffer[1 + masked.start..1 + masked.end].fill(ncbistdaa::X);
            }
        }
    }
    buffer
}

// No NCBI counterpart: the counters of the SEG runs and of the window copies, for the line at
// exit; they change no value.
static SEG_RUNS: AtomicU64 = AtomicU64::new(0);
static WINDOW_COPIES: AtomicU64 = AtomicU64::new(0);

/// LOSAT_X_RPSSEGONCE: one more in `counter`, with LOSAT_X_STATS.
fn count(counter: &AtomicU64) {
    if crate::utils::xstats::on() {
        counter.fetch_add(1, Relaxed);
    }
}

/// LOSAT_X_RPSSEGONCE: with LOSAT_X_STATS, the `[X_STATS] RPSSEGONCE seg_runs=N window_copies=M`
/// line at exit (only when M is not zero): the frames that SEG ran on and the copies that
/// `window_range` made (one more each time `RedoMatch::redo_window` makes a window's range again);
/// none with `LOSAT_X_RPSSEGONCE=0`.
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(crate) fn x_rpssegonce_print_summary() {
    if !crate::utils::xstats::on() {
        return;
    }
    let copies = WINDOW_COPIES.load(Relaxed);
    if copies > 0 {
        let runs = SEG_RUNS.load(Relaxed);
        crate::report::ostream::diag_line!(
            "[X_STATS] RPSSEGONCE seg_runs={runs} window_copies={copies}"
        );
    }
}

#[cfg(test)]
#[path = "x_frame_seg_tests.rs"]
mod tests;
