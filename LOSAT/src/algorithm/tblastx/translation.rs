//! Translation and frame generation for TBLASTX
//!
//! This module handles translation of DNA sequences to amino acid sequences
//! and generation of all six reading frames.
//!
//! NCBI BLAST style: Each translated sequence is wrapped with sentinel bytes
//! at the beginning and end to ensure proper extension termination.
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:438-453

use std::sync::atomic::{AtomicU64, Ordering};

use super::constants::SENTINEL_BYTE;
use super::x_packed_translate::{
    x_code_tables, x_count_codons, x_phase_residues, x_xlate_simd, XCodonTables,
};
use super::x_work_board::XBoard;
use crate::sequence::packed_subject::PackedRef;
use crate::sequence::shared_letters::SharedLetters;
use crate::utils::genetic_code::{complement, revcomp, GeneticCode};
use crate::utils::matrix::aa_char_to_ncbistdaa;
use crate::utils::threading::SearchPool;

/// A query frame: its letters are shared with the lookup contexts.
pub type QueryFrame = Frame<SharedLetters>;

/// A frame with letters of its own: a subject's, or a query's until its masks are written.
pub type OwnedFrame = Frame<Vec<u8>>;

/// A frame containing translated sequence and metadata
#[derive(Debug, Clone)]
pub struct Frame<L> {
    /// Frame number: 1..3 for forward, -1..-3 for reverse
    pub frame: i8,
    /// Translated amino acid sequence with NCBI-style sentinel bytes.
    ///
    /// Layout: [SENTINEL_BYTE, aa_0, aa_1, ..., aa_n-1, SENTINEL_BYTE]
    /// - `aa_seq[0]` = SENTINEL_BYTE (0) - NCBI NULLB
    /// - `aa_seq[1..len-1]` = actual amino acids (encoded in NCBISTDAA 1-27)
    /// - `aa_seq[len-1]` = SENTINEL_BYTE (0) - NCBI NULLB
    ///
    /// When accessing amino acid at logical position i, use `aa_seq[i + 1]`.
    /// When reporting coordinates, subtract 1 from the raw position.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:438-453
    /// The first and the last letter of each translated frame are the `NULLB` sentinel.
    pub aa_seq: L,
    /// Unmasked amino acid sequence (NCBI `sequence_nomask` semantics), including sentinels.
    ///
    /// NCBI BLAST preserves a copy of the unmasked query sequence buffer, then overwrites
    /// masked residues in the working sequence with X.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1381-1382
    pub aa_seq_nomask: Option<L>,
    /// Number of actual amino acids (excluding sentinels)
    pub aa_len: usize,
    /// Original DNA sequence length
    pub orig_len: usize,
    /// SEG-masked AA intervals (logical positions, frame-specific)
    /// Seeds should not be generated from these positions
    pub seg_masks: Vec<(usize, usize)>,
}

impl From<OwnedFrame> for QueryFrame {
    fn from(frame: OwnedFrame) -> Self {
        Self {
            frame: frame.frame,
            aa_seq: frame.aa_seq.into(),
            aa_seq_nomask: frame.aa_seq_nomask.map(Into::into),
            aa_len: frame.aa_len,
            orig_len: frame.orig_len,
            seg_masks: frame.seg_masks,
        }
    }
}

/// Convert a codon to amino acid index in NCBISTDAA encoding (0-27)
/// Reference: NCBI BLAST uses NCBISTDAA for all internal sequence representation
fn codon_to_aa_ncbistdaa(codon: &[u8], table: &GeneticCode) -> u8 {
    let aa = table.get(codon);
    aa_char_to_ncbistdaa(aa)
}

/// Translate a DNA sequence to an amino acid sequence with NCBI-style sentinels.
///
/// NCBI BLAST places NULLB sentinel bytes at the beginning and end of each
/// translated sequence to ensure proper extension termination.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:438-453
///
/// Returns (aa_seq_with_sentinels, actual_aa_count)
fn translate_sequence(seq: &[u8], table: &GeneticCode) -> (Vec<u8>, usize) {
    let len_aa = seq.len() / 3;
    // +2 for sentinel bytes at beginning and end
    let mut aa_seq = Vec::with_capacity(len_aa + 2);

    // NCBI BLAST style: sentinel at the beginning
    aa_seq.push(SENTINEL_BYTE);

    for chunk in seq.chunks(3) {
        if chunk.len() == 3 {
            aa_seq.push(codon_to_aa_ncbistdaa(chunk, table));
        }
    }

    // NCBI BLAST style: sentinel at the end
    aa_seq.push(SENTINEL_BYTE);

    (aa_seq, len_aa)
}

/// The residue of codon `offset` of `frame` (+1..+3, -1..-3) of `sequence` as the search
/// translates it: the residue `generate_frames` puts at index `offset + 1` of that frame (the
/// codon from `3 * offset + |frame| - 1` of the sequence, or of its reverse complement
/// `revcomp`, translated by `codon_to_aa_ncbistdaa`). The report reads single codons
/// with it (the engine counts of the Seq-aligns, `report::engine_counts`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
pub(crate) fn frame_residue(sequence: &[u8], frame: i8, offset: usize, table: &GeneticCode) -> u8 {
    let first = 3 * offset + frame.unsigned_abs() as usize - 1;
    if frame > 0 {
        codon_to_aa_ncbistdaa(&sequence[first..first + 3], table)
    } else {
        // `revcomp(sequence)[j]` is `complement(sequence[len - 1 - j])`.
        let last = sequence.len() - 1 - first;
        codon_to_aa_ncbistdaa(
            &[
                complement(sequence[last]),
                complement(sequence[last - 1]),
                complement(sequence[last - 2]),
            ],
            table,
        )
    }
}

/// Generate all six reading frames (3 forward + 3 reverse) for a DNA sequence
///
/// # Arguments
/// * `seq` - DNA sequence to translate
/// * `table` - Genetic code table to use for translation
///
/// # Returns
/// Vector of OwnedFrame structures, one for each valid reading frame.
/// Each frame's aa_seq contains sentinel bytes at positions 0 and len-1.
/// Amino acids are encoded in NCBISTDAA (0-27).
pub fn generate_frames(seq: &[u8], table: &GeneticCode) -> Vec<OwnedFrame> {
    let mut frames = Vec::with_capacity(6);
    let rev_seq = revcomp(seq);
    let seq_len = seq.len();

    // Forward (Frames 1,2,3)
    for i in 0..3 {
        if i + 3 <= seq_len {
            let (aa_seq, aa_len) = translate_sequence(&seq[i..], table);
            frames.push(OwnedFrame {
                frame: (i as i8) + 1,
                aa_seq,
                aa_seq_nomask: None,
                aa_len,
                orig_len: seq_len,
                seg_masks: Vec::new(),
            });
        }
    }
    // Reverse (Frames -1,-2,-3)
    for i in 0..3 {
        if i + 3 <= rev_seq.len() {
            let (aa_seq, aa_len) = translate_sequence(&rev_seq[i..], table);
            frames.push(OwnedFrame {
                frame: -((i as i8) + 1),
                aa_seq,
                aa_seq_nomask: None,
                aa_len,
                orig_len: seq_len,
                seg_masks: Vec::new(),
            });
        }
    }
    frames
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1216-1218
// Shared with the translated chunk walk (`common::translated_chunks::frame_length`).
pub(crate) use crate::algorithm::common::translated_chunks::frame_length;

/// The residues of frame `frame` (+1..+3, -1..-3) of `generate_frames(seq, table)` without its
/// sentinels, appended to `out`, and their number; `None` (and `out` unchanged) where
/// `generate_frames` makes no such frame. `residues` is the table of the code
/// (`x_codon_residues(table)`). Only that frame is translated, and no reverse complement is made.
pub(crate) fn translate_frame_into(
    seq: &[u8],
    frame: i8,
    residues: &[u8; 4096],
    out: &mut Vec<u8>,
) -> Option<usize> {
    let count = frame_length(seq.len(), frame)?;
    let i = usize::from(frame.unsigned_abs()) - 1;
    if frame > 0 {
        x_codons_into(&seq[i..i + 3 * count], false, residues, out);
    } else {
        x_codons_into(
            &seq[seq.len() - i - 3 * count..seq.len() - i],
            true,
            residues,
            out,
        );
    }
    Some(count)
}

/// Appends to `out` the residue (`codon_to_aa_ncbistdaa`, read from the code's table `residues`,
/// `x_codon_residues`) of every codon of `letters` (a multiple of three letters) read forward, or
/// with `reverse` of every codon of their reverse complement (`revcomp(letters)`) read forward.
pub(crate) fn x_codons_into(
    letters: &[u8],
    reverse: bool,
    residues: &[u8; 4096],
    out: &mut Vec<u8>,
) {
    debug_assert_eq!(letters.len() % 3, 0, "whole codons");
    let masks = x_letter_masks();
    if reverse {
        // codon k of `revcomp(letters)` is the complements of the letters of the k-th triple
        // from the end, last letter first
        let mask = |letter: u8| usize::from(masks.reverse[usize::from(letter)]);
        out.extend(
            letters
                .rchunks_exact(3)
                .map(|codon| residues[mask(codon[2]) << 8 | mask(codon[1]) << 4 | mask(codon[0])]),
        );
    } else {
        let mask = |letter: u8| usize::from(masks.forward[usize::from(letter)]);
        out.extend(
            letters
                .chunks_exact(3)
                .map(|codon| residues[mask(codon[0]) << 8 | mask(codon[1]) << 4 | mask(codon[2])]),
        );
    }
}

/// The bases a window of `x_generate_frames_in_windows` holds: one window of a subject's letters
/// and two letters of the window before it (3 x 2^16 bases, 192 KiB). A window of
/// `x_frames_on_pool` translates the codon starts of as many letters (and reads the two letters
/// after them).
pub(crate) const X_FRAME_WINDOW: usize = 3 << 16;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
// `x_generate_frames_in_windows` and `x_frames_on_pool` are `generate_frames` of a subject whose
// letters are read in windows, without the subject's letters or their reverse complement in
// memory at once. Each codon start q (0 <= q <= len - 3) gives the residue of forward frame q % 3
// at index q / 3 (the codon letters q..q+3) and of reverse frame r % 3 at index r / 3 with
// r = len - 3 - q (the complements of letters q+2, q+1, q, in that order: `revcomp` is
// `rev().map(complement)`). Every residue of the six frames of `generate_frames` is the
// translation of the same three letters by the same `codon_to_aa_ncbistdaa`, so the frames are
// the same: the frames that exist (`i + 3 <= len`), in the same order, with the same lengths,
// sentinels and residues. `x_generate_frames_in_windows` fills the residues in one pass over
// the letters; `x_frames_on_pool` gives each window's codon starts their own indices of the six
// frames, so its windows can be translated in any order and on any thread.
/// The frames `generate_frames` makes of the `len` letters that `fill` writes: `fill(from, out)`
/// writes the letters `[from, from + out.len())`; it is called for consecutive windows that cover
/// `[0, len)` once, in order.
pub(crate) fn x_generate_frames_in_windows(
    len: usize,
    fill: &mut dyn FnMut(usize, &mut [u8]),
    table: &GeneticCode,
) -> Vec<OwnedFrame> {
    if crate::utils::xstats::on() {
        ONE_PASS_SETS.fetch_add(1, Ordering::Relaxed);
    }
    x_frames_in_windows(len, X_FRAME_WINDOW, fill, table)
}

fn x_frames_in_windows(
    len: usize,
    window: usize,
    fill: &mut dyn FnMut(usize, &mut [u8]),
    table: &GeneticCode,
) -> Vec<OwnedFrame> {
    let frame_of = |frame: i8, i: usize| {
        let aa_len = (len - i) / 3;
        OwnedFrame {
            frame,
            aa_seq: vec![SENTINEL_BYTE; aa_len + 2],
            aa_seq_nomask: None,
            aa_len,
            orig_len: len,
            seg_masks: Vec::new(),
        }
    };
    let mut forward: Vec<OwnedFrame> = (0..3)
        .filter(|i| i + 3 <= len)
        .map(|i| frame_of(i as i8 + 1, i))
        .collect();
    let mut reverse: Vec<OwnedFrame> = (0..3)
        .filter(|i| i + 3 <= len)
        .map(|i| frame_of(-(i as i8 + 1), i))
        .collect();
    let residues = x_codon_residues(table);
    let masks = x_letter_masks();
    // `letters` holds the letters [start, end): the codon starts not yet translated (at most two
    // letters of the last window) and the window just filled.
    let mut letters: Vec<u8> = Vec::with_capacity(window.min(len) + 2);
    let mut start = 0usize;
    let mut end = 0usize;
    while end < len {
        let to = (end + window).min(len);
        let kept = letters.len();
        letters.resize(kept + (to - end), 0);
        fill(end, &mut letters[kept..]);
        end = to;
        // The codon starts whose three letters are in [start, end).
        let codons_end = end.saturating_sub(2).max(start);
        if forward.len() == 3 {
            // Codon starts q = q0, q0 + 3, ... of forward frame f (q % 3 = f, index q / 3, ascending)
            // are those of one reverse frame ((len - 3 - q) % 3, index (len - 3 - q) / 3, descending).
            for f in 0..3 {
                let q0 = start + (f + 3 - start % 3) % 3;
                if q0 >= codons_end {
                    continue;
                }
                let count = (codons_end - q0).div_ceil(3);
                let k0 = q0 / 3;
                let r0 = len - 3 - q0;
                let (ir, kr0) = (r0 % 3, r0 / 3);
                let fw = &mut forward[f].aa_seq[1 + k0..1 + k0 + count];
                let rv = &mut reverse[ir].aa_seq[2 + kr0 - count..2 + kr0];
                let codons = letters[q0 - start..end - start].chunks_exact(3);
                for ((codon, out_f), out_r) in codons.zip(fw.iter_mut()).zip(rv.iter_mut().rev()) {
                    let (b0, b1, b2) = (codon[0] as usize, codon[1] as usize, codon[2] as usize);
                    *out_f = residues[usize::from(masks.forward[b0]) << 8
                        | usize::from(masks.forward[b1]) << 4
                        | usize::from(masks.forward[b2])];
                    *out_r = residues[usize::from(masks.reverse[b2]) << 8
                        | usize::from(masks.reverse[b1]) << 4
                        | usize::from(masks.reverse[b0])];
                }
            }
        } else {
            for q in start..codons_end {
                let at = q - start;
                let (b0, b1, b2) = (letters[at], letters[at + 1], letters[at + 2]);
                forward[q % 3].aa_seq[q / 3 + 1] = codon_to_aa_ncbistdaa(&[b0, b1, b2], table);
                let r = len - 3 - q;
                reverse[r % 3].aa_seq[r / 3 + 1] =
                    codon_to_aa_ncbistdaa(&[complement(b2), complement(b1), complement(b0)], table);
            }
        }
        letters.drain(..codons_end - start);
        start = codons_end;
    }
    forward.append(&mut reverse);
    forward
}

// No NCBI counterpart: reads the LOSAT_X_TBXFRAMEPAR variable once; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_TBXFRAMEPAR): a switch of the strict set (`utils/xswitch.rs`): on unless it
/// is `0`.
pub(crate) fn x_frame_par() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXFRAMEPAR"))
}

/// The frames `generate_frames` makes of the `len` letters that `fill` writes (`fill(from, out)`
/// writes the letters `[from, from + out.len())`, for any range, on any thread, in any order):
/// EXPERIMENT (LOSAT_X_TBXFRAMEPAR, on unless it is `0`) made window by window on the threads of
/// `pool`, the run's search pool (`x_frames_on_pool`, in the memory of `kept`); with the switch at
/// `0`, in the one pass of `x_generate_frames_in_windows` on this thread.
pub(crate) fn x_subject_frames(
    len: usize,
    fill: &(dyn Fn(usize, &mut [u8]) + Sync),
    table: &GeneticCode,
    pool: &SearchPool<'_>,
    kept: &mut Vec<OwnedFrame>,
) -> Vec<OwnedFrame> {
    if x_frame_par() {
        x_frames_on_pool(len, X_FRAME_WINDOW, fill, table, pool, kept)
    } else {
        x_generate_frames_in_windows(len, &mut |from, out| fill(from, out), table)
    }
}

// No NCBI counterpart: reads the LOSAT_X_TBXPACKXLATE variable once; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_TBXPACKXLATE): a switch of the strict set (`utils/xswitch.rs`): on unless it
/// is `0`.
fn x_pack_xlate() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXPACKXLATE"))
}

/// The bases of a subject held as 2-bit codes (a record packed as read, a sequence of a database),
/// for the windows of `x_frames_on_pool`: `direct` (LOSAT_X_TBXPACKXLATE) translates its bytes, else
/// their letters are made first.
struct XStoredBases<'a> {
    view: PackedRef<'a>,
    direct: bool,
}

impl XWindowLetters for XStoredBases<'_> {
    type Start = ();

    fn start(&self, _: usize) {}

    fn fill(&self, (): (), from: usize, out: &mut [u8]) {
        self.view.bases_into(from, out);
    }

    fn packed(&self) -> Option<&[u8]> {
        self.direct.then(|| self.view.packed())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
// NCBI translates the 2-bit subject of the preliminary stage from its compressed bytes.
/// The frames `generate_frames` makes of the bases of `view` (`PackedRef::bases_into`):
/// `x_subject_frames` of a subject held as 2-bit codes. EXPERIMENT (LOSAT_X_TBXPACKXLATE, on unless
/// it is `0`): the windows are translated from its bytes, without their letters. `kept` is as for
/// `x_frames_on_pool`.
pub(crate) fn x_stored_frames(
    view: PackedRef<'_>,
    table: &GeneticCode,
    pool: &SearchPool<'_>,
    kept: &mut Vec<OwnedFrame>,
) -> Vec<OwnedFrame> {
    if x_frame_par() {
        let bases = XStoredBases {
            view,
            direct: x_pack_xlate(),
        };
        x_frames_on_pool(view.len(), X_FRAME_WINDOW, &bases, table, pool, kept)
    } else {
        x_generate_frames_in_windows(
            view.len(),
            &mut |from, out| view.bases_into(from, out),
            table,
        )
    }
}

/// The board of the search whose subject this thread searches (LOSAT_X_TBXBOARD, `x_work_board.rs`:
/// native searches with threads); none inside an item of a board, which makes no set of its own.
fn x_board<'a>() -> Option<&'a XBoard> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if !crate::utils::xitems::in_item() {
        return crate::algorithm::tblastx::x_work_board::current().map(|(board, _)| board);
    }
    None
}

/// `run(i)` for every `i < n`, on the threads of `pool`: this thread takes the items in order and
/// the pool's idle threads take the next ones, and this thread never runs another job of the pool
/// meanwhile. The items go to the search's board where there is one (`x_board`): the threads of its
/// subject loop that have no subject left take items from the board only (`XBoard::help`), so they
/// would never run a job of the pool. Elsewhere (LOSAT Web, LOSAT_X_TBXBOARD=0) they are the pool's
/// jobs (`utils/xitems.rs` `x_each`). Without threads (a search of one thread, whose pool is its
/// caller; a build without the `parallel` feature; WebAssembly without `wasm-threads`) they run one
/// after another on this thread, and so does an only item, which no other thread could make
/// shorter. Returns when every item has run.
pub(crate) fn x_each_on_pool(pool: &SearchPool<'_>, n: usize, run: &(dyn Fn(usize) + Sync)) {
    if n < 2 || !pool.enabled() {
        (0..n).for_each(run);
    } else if let Some(board) = x_board() {
        board.run_groups(n, &|i, _| run(i));
    } else {
        pool.install(|| crate::utils::xitems::x_each(n, run));
    }
}

thread_local! {
    /// This thread's letters of a window of `x_frames_on_pool`, kept from window to window and from
    /// subject to subject: one allocation per thread and run. A run's pool threads end with the run
    /// (the command's one search, or all the searches of a library or Web call); the thread that
    /// called the search frees its own (`XWindowLettersOfRun`).
    static X_WINDOW_LETTERS: std::cell::Cell<Vec<u8>> = const { std::cell::Cell::new(Vec::new()) };
}

/// Held by the thread that calls a search, for as long as the search runs: its window of letters
/// (`X_WINDOW_LETTERS`) is freed when the search ends, so that a library's thread keeps nothing.
pub(crate) struct XWindowLettersOfRun;

impl Drop for XWindowLettersOfRun {
    fn drop(&mut self) {
        drop(X_WINDOW_LETTERS.take());
    }
}

/// Slices of the six frames: for each residue class f of codon starts (q % 3 = f), residues of
/// forward frame f and as many of reverse frame (len - 3 - f) % 3, empty where the class has no
/// codon start.
type XClassResidues<'a> = [(&'a mut [u8], &'a mut [u8]); 3];

/// The codon starts from `from` on that no window of `x_frames_on_pool` has taken yet, and their
/// residues in the six frames.
struct XCodonsLeft<'a> {
    from: usize,
    residues: XClassResidues<'a>,
}

impl<'a> XCodonsLeft<'a> {
    /// Takes the codon starts up to `to`: the first of them, and their residues.
    fn take(&mut self, to: usize) -> (usize, XClassResidues<'a>) {
        let from = std::mem::replace(&mut self.from, to);
        let mut f = 0;
        let taken = self.residues.each_mut().map(|(forward, reverse)| {
            // The codon starts of class f before `x`.
            let before = |x: usize| (x + 2 - f) / 3;
            let count = before(to) - before(from);
            f += 1;
            // Those of the forward frame are its next residues, those of the reverse frame its last.
            let (head, rest) = std::mem::take(forward).split_at_mut(count);
            *forward = rest;
            let all = std::mem::take(reverse);
            let at = all.len() - count;
            let (rest, tail) = all.split_at_mut(at);
            *reverse = rest;
            (head, tail)
        });
        (from, taken)
    }
}

/// The letters of the windows of `x_frames_on_pool`. Any `Fn(from, out)` that writes the letters
/// `[from, from + out.len())` is one, with nothing to start; a record whose ambiguous letters are
/// resolved from one generator of random numbers starts each window with the generator's state
/// there (`subjects.rs`).
pub(crate) trait XWindowLetters: Sync {
    /// What a window needs from the windows before it.
    type Start;

    /// The start of window `w`: called once for every window, in the order of the windows (under
    /// the lock with which the threads take them).
    fn start(&self, w: usize) -> Self::Start;

    /// Writes the letters `[from, from + out.len())` of the window that `start` belongs to: its
    /// codon starts and the two letters after the last of them. Called on the thread that took the
    /// window, in any order.
    fn fill(&self, start: Self::Start, from: usize, out: &mut [u8]);

    /// The letters as 2-bit codes, four a byte from the high bits (`PackedRef::packed`), where they
    /// are held so and all are A, C, G or T: the windows are then translated from these bytes, and
    /// `fill` is not called.
    fn packed(&self) -> Option<&[u8]> {
        None
    }
}

/// What the windows of `x_frames_on_pool` are translated with.
enum XWindowTables<'a> {
    /// The letters that `XWindowLetters::fill` writes: the residues of the code and the words of the
    /// letters.
    Letters(&'a [u8; 4096], &'static XCodonWords),
    /// The bytes of `XWindowLetters::packed`: the codon tables of the code and whether the vector
    /// loops run.
    Packed(&'a [u8], &'static XCodonTables, bool),
}

impl<F: Fn(usize, &mut [u8]) + Sync + ?Sized> XWindowLetters for F {
    type Start = ();

    fn start(&self, _: usize) {}

    fn fill(&self, (): (), from: usize, out: &mut [u8]) {
        self(from, out);
    }
}

/// `x_generate_frames_in_windows` with windows that can run on any thread in any order: window w
/// translates the codon starts q in `[w * window, min((w + 1) * window, len - 2))` (reading the
/// letters up to two past them), whose residues have indices of their own in each frame: those of
/// forward frame q % 3 follow the earlier windows' (index q / 3), those of the reverse frame
/// (len - 3 - q) % 3 come before them (index (len - 3 - q) / 3). The windows run on the threads of
/// `pool` (`x_each_on_pool`), each item taking the next one (`XCodonsLeft`); each fills its letters
/// (`XWindowLetters::fill` from `w * window`) in a buffer that its thread keeps for the next
/// window, or reads its codons from the subject's 2-bit bytes (`XWindowLetters::packed`; a window
/// is then a multiple of 12, so that each starts at the first base of a byte and at class 0). The
/// frames are those of `x_generate_frames_in_windows` (the same residues at the same
/// indices, the same lengths and sentinels), whichever thread translates which window and in which
/// order: one form for every subject, at every thread count. The frames are made in the memory of
/// `kept`, frames that a thread keeps from an earlier subject (`x_keep_frames`; none at first).
pub(crate) fn x_frames_on_pool<L: XWindowLetters + ?Sized>(
    len: usize,
    window: usize,
    window_letters: &L,
    table: &GeneticCode,
    pool: &SearchPool<'_>,
    kept: &mut Vec<OwnedFrame>,
) -> Vec<OwnedFrame> {
    assert!(window > 0, "a window holds codon starts");
    // The frames of one strand: 3, or one per codon start of a subject shorter than 5 bases.
    let strand = len.saturating_sub(2).min(3);
    let mut frames = std::mem::take(kept);
    frames.resize_with(2 * strand, || OwnedFrame {
        frame: 0,
        aa_seq: Vec::new(),
        aa_seq_nomask: None,
        aa_len: 0,
        orig_len: 0,
        seg_masks: Vec::new(),
    });
    for (at, frame) in frames.iter_mut().enumerate() {
        let i = at % strand;
        let number = i as i8 + 1;
        let aa_len = (len - i) / 3;
        let mut aa_seq = std::mem::take(&mut frame.aa_seq);
        if aa_seq.capacity() < aa_len + 2 {
            // A frame of 1 MiB or more is mapped, and lent by the pool of mapped buffers: the
            // subjects of a genome differ in length, so the room that the frames of one left in
            // glibc's heap was too short for the next one's and stayed resident beside them.
            aa_seq = crate::utils::x_mapped::X_BYTES.x_zeros_or_lent(aa_len + 2);
        }
        // What an earlier subject left in the memory stays: the windows write every residue.
        aa_seq.resize(aa_len + 2, SENTINEL_BYTE);
        aa_seq[0] = SENTINEL_BYTE;
        aa_seq[aa_len + 1] = SENTINEL_BYTE;
        *frame = OwnedFrame {
            frame: if at < strand { number } else { -number },
            aa_seq,
            aa_seq_nomask: None,
            aa_len,
            orig_len: len,
            seg_masks: Vec::new(),
        };
    }
    let (forward, reverse) = frames.split_at_mut(strand);
    // The codon starts are 0..starts; the windows split them. A record allocates nothing for it.
    let starts = len.saturating_sub(2);
    {
        let mut residues = XClassResidues::default();
        for (f, frame) in forward.iter_mut().enumerate() {
            residues[f].0 = &mut frame.aa_seq[1..1 + frame.aa_len];
        }
        // Reverse frame r holds the codon starts of class (len - 3 - r) % 3, as many as that
        // forward frame, which exists when frame r does.
        for (r, frame) in reverse.iter_mut().enumerate() {
            residues[(len - 3 - r) % 3].1 = &mut frame.aa_seq[1..1 + frame.aa_len];
        }
        let left = std::sync::Mutex::new(XCodonsLeft { from: 0, residues });
        let of_code;
        let tables = match window_letters.packed() {
            Some(packed) => {
                assert_eq!(window % 12, 0, "a window of packed bases starts at a byte");
                XWindowTables::Packed(packed, x_code_tables(table), x_xlate_simd())
            }
            None => {
                of_code = x_codon_residues(table);
                XWindowTables::Letters(&of_code, x_codon_words())
            }
        };
        // Every item takes the next window, whatever its own number.
        let run = |_: usize| {
            let (from, to, mut out, start) = {
                let mut left = left.lock().unwrap_or_else(|e| e.into_inner());
                let to = (left.from + window).min(starts);
                let (from, out) = left.take(to);
                (from, to, out, window_letters.start(from / window))
            };
            let (of_code, words) = match tables {
                XWindowTables::Letters(of_code, words) => (of_code, words),
                XWindowTables::Packed(packed, tables, simd) => {
                    // Every byte from the window's first on: the kernel's loads end with them.
                    let packed = &packed[from / 4..];
                    let (mut vector, mut all) = (0, 0);
                    for (f, (forward, reverse)) in out.iter_mut().enumerate() {
                        if !forward.is_empty() {
                            vector += x_translate_packed(packed, f, forward, reverse, tables, simd);
                            all += forward.len();
                        }
                    }
                    x_count_codons(vector, all);
                    return;
                }
            };
            X_WINDOW_LETTERS.with(|kept| {
                let mut letters = kept.take();
                letters.clear();
                // A whole window at once, also for a shorter subject: the buffer never grows, and
                // the pages past a short subject's letters are not touched.
                letters.reserve_exact(window + 2);
                letters.resize(to + 2 - from, 0);
                window_letters.fill(start, from, &mut letters);
                for (f, (forward, reverse)) in out.iter_mut().enumerate() {
                    // The codon starts q0, q0 + 3, ... of class f.
                    let q0 = from + (f + 3 - from % 3) % 3;
                    if !forward.is_empty() {
                        let codons = &letters[q0 - from..];
                        x_translate_codons(codons, forward, reverse, of_code, words);
                    }
                }
                kept.set(letters);
            });
        };
        if crate::utils::xstats::on() {
            let sets = if !pool.enabled() {
                &CALLER_SETS
            } else if x_board().is_some() {
                &BOARD_SETS
            } else {
                &POOL_SETS
            };
            sets.fetch_add(1, Ordering::Relaxed);
        }
        x_each_on_pool(pool, starts.div_ceil(window), &run);
    }
    frames
}

/// Leaves the memory of `frames`, which nothing reads any more, in `kept` for the thread's next
/// subject (`x_frames_on_pool`). Of frames that together have 1 MiB or more, each one of that size
/// goes to the pool of mapped buffers (64-bit glibc), and the others are freed.
pub(crate) fn x_keep_frames(kept: &mut Vec<OwnedFrame>, mut frames: Vec<OwnedFrame>) {
    let bytes: usize = frames.iter().map(|frame| frame.aa_seq.capacity()).sum();
    if bytes > 0 && bytes < crate::utils::x_mapped::X_MAPPED_FROM {
        *kept = frames;
        return;
    }
    for frame in &mut frames {
        crate::utils::x_mapped::X_BYTES.give(&mut frame.aa_seq);
    }
}

/// Ends the use of a subject's preliminary `frames`: those of a subject with HSPs (`has_hits`) are
/// freed before its first linking call, where the heap peaks, others are kept for the worker's next
/// subject (`x_keep_frames`).
pub(crate) fn x_end_preliminary_frames(
    kept: &mut Vec<OwnedFrame>,
    frames: Vec<OwnedFrame>,
    has_hits: bool,
) {
    if has_hits {
        x_free_frames(frames);
    } else {
        x_keep_frames(kept, frames);
    }
}

/// Frees `frames`, of which the pool of mapped buffers may have lent some.
pub(crate) fn x_free_frames(frames: Vec<OwnedFrame>) {
    for frame in &frames {
        if crate::utils::x_mapped::x_is_mapped(frame.aa_seq.capacity()) {
            crate::utils::x_mapped::X_BYTES.x_disown(&frame.aa_seq);
        }
    }
}

// No NCBI counterpart for the attribute: on wasm32 (LOSAT Web) the codons of one class in one
// window stay a call of their own, for the reason at `core::blast_encoding::pack_groups`: V8
// changes a function to its optimized code only at a later call, and the loops of the code before
// that write one counter for all threads.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1299-1308
/// Translates the codons `letters[0..3]`, `letters[3..6]`, ... into `forward`, ascending, and
/// their reverse complements into `reverse`, descending (as `x_frames_in_windows` does), with one
/// read of `words` per letter for the two residues.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn x_translate_codons(
    letters: &[u8],
    forward: &mut [u8],
    reverse: &mut [u8],
    residues: &[u8; 4096],
    words: &XCodonWords,
) {
    let codons = letters.chunks_exact(3);
    debug_assert_eq!(codons.len(), forward.len());
    for ((codon, out_f), out_r) in codons.zip(forward.iter_mut()).zip(reverse.iter_mut().rev()) {
        let word = words[0][usize::from(codon[0])]
            | words[1][usize::from(codon[1])]
            | words[2][usize::from(codon[2])];
        *out_f = residues[(word & 0xfff) as usize];
        *out_r = residues[(word >> 16 & 0xfff) as usize];
    }
}

// No NCBI counterpart for the attribute: a call of its own on wasm32, as `x_translate_codons`.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:521-553
/// Translates the codons at bases `class`, `class + 3`, ... of `packed` into `forward`, ascending,
/// and their reverse complements into `reverse`, descending; returns those the vector loop read.
#[cfg_attr(target_arch = "wasm32", inline(never))]
fn x_translate_packed(
    packed: &[u8],
    class: usize,
    forward: &mut [u8],
    reverse: &mut [u8],
    tables: &XCodonTables,
    simd: bool,
) -> usize {
    x_phase_residues(packed, class, forward.len(), tables, forward, reverse, simd)
}

// No NCBI counterpart: counters for LOSAT_X_STATS that tell how a subject's frames were made
// (`x_subject_frames`); they do not change any value NCBI computes.
/// Frame sets (a subject's six frames) made in windows by a search with threads, where its windows
/// go to the search's board and where they are jobs of its pool (`x_each_on_pool`; a set of one
/// window stays on its thread); in windows on the caller's thread (a pool without threads); and in
/// the one pass (switch at `0`).
static BOARD_SETS: AtomicU64 = AtomicU64::new(0);
static POOL_SETS: AtomicU64 = AtomicU64::new(0);
static CALLER_SETS: AtomicU64 = AtomicU64::new(0);
static ONE_PASS_SETS: AtomicU64 = AtomicU64::new(0);

/// The summary line (printed by `main` at exit) with LOSAT_X_STATS: how the subjects' frames were
/// made (`x_subject_frames`).
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    if crate::utils::xstats::on() {
        crate::report::ostream::diag_line!(
            "[X_STATS] TBXFRAMEPAR board_sets={} pool_sets={} caller_sets={} one_pass_sets={}",
            BOARD_SETS.load(Ordering::Relaxed),
            POOL_SETS.load(Ordering::Relaxed),
            CALLER_SETS.load(Ordering::Relaxed),
            ONE_PASS_SETS.load(Ordering::Relaxed)
        );
    }
}

/// The ncbi4na mask (`base_mask`) of every byte as a codon letter, and of its complement
/// (`complement`, the map of `revcomp`).
struct XLetterMasks {
    forward: [u8; 256],
    reverse: [u8; 256],
}

fn x_letter_masks() -> &'static XLetterMasks {
    static MASKS: std::sync::OnceLock<XLetterMasks> = std::sync::OnceLock::new();
    MASKS.get_or_init(|| XLetterMasks {
        forward: std::array::from_fn(|byte| crate::utils::genetic_code::base_mask(byte as u8)),
        reverse: std::array::from_fn(|byte| {
            crate::utils::genetic_code::base_mask(complement(byte as u8))
        }),
    })
}

/// What letter `b` at place `i` of a codon adds (`words[i][b]`) to the two indices of
/// `x_codon_residues`: to the codon's in bits 0 to 11 (its mask at `8 - 4 * i`), and to its
/// reverse complement's in bits 16 to 27 (its complement's mask at `4 * i`, the last letter being
/// the first there).
type XCodonWords = [[u32; 256]; 3];

// The masks of a letter and of its complement come from `XLetterMasks` as they are: the second is
// not a function of the first (`complement` leaves `U` as it is).
fn x_codon_words() -> &'static XCodonWords {
    static WORDS: std::sync::OnceLock<XCodonWords> = std::sync::OnceLock::new();
    WORDS.get_or_init(|| {
        let masks = x_letter_masks();
        std::array::from_fn(|i| {
            std::array::from_fn(|b| {
                u32::from(masks.forward[b]) << (8 - 4 * i)
                    | u32::from(masks.reverse[b]) << (16 + 4 * i)
            })
        })
    })
}

/// A letter of each ncbi4na mask: `base_mask(X_MASK_LETTERS[m]) == m`.
const X_MASK_LETTERS: [u8; 16] = *b"-ACMGRSVTWYHKDBN";

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:369-425 (`s_CodonToAA`, which
// `GeneticCode::get` ports)
// `GeneticCode::get` reads a codon only through the masks of its three letters (`base_mask`;
// its table read gives the loop's residue for single-bit masks), so the residue of a codon
// is the residue of any codon with the same masks: here, of the letters `X_MASK_LETTERS`.
/// The NCBIstdaa residue `codon_to_aa_ncbistdaa` gives every codon with masks (m0, m1, m2), at
/// index m0 << 8 | m1 << 4 | m2; one table per thread for the last genetic code asked for.
pub(crate) fn x_codon_residues(table: &GeneticCode) -> std::rc::Rc<[u8; 4096]> {
    thread_local! {
        static LAST: std::cell::RefCell<Option<([u8; 64], std::rc::Rc<[u8; 4096]>)>> =
            const { std::cell::RefCell::new(None) };
    }
    LAST.with(|last| {
        let mut last = last.borrow_mut();
        if let Some((code, residues)) = last.as_ref() {
            if *code == table.table {
                return std::rc::Rc::clone(residues);
            }
        }
        let residues = std::rc::Rc::new(std::array::from_fn(|index| {
            let codon = [
                X_MASK_LETTERS[index >> 8],
                X_MASK_LETTERS[(index >> 4) & 15],
                X_MASK_LETTERS[index & 15],
            ];
            codon_to_aa_ncbistdaa(&codon, table)
        }));
        *last = Some((table.table, std::rc::Rc::clone(&residues)));
        residues
    })
}

#[cfg(test)]
#[path = "translation_inline_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "translation_tests.rs"]
mod translation_tests;
