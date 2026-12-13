//! EXPERIMENT (LOSAT_X_BPUNGAPSENT): blastp's two-hit ungapped extension (`s_BlastAaExtendTwoHit`
//! with the `s_BlastAaExtendLeft` / `s_BlastAaExtendRight` walks) for word size 3, inlined into the
//! candidate closure of the fused seed loop (`blast_engine.rs`), with walks that the sentinels stop
//! instead of a bound.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 (the walks) and
//! 1089-1155 (`s_BlastAaExtendTwoHit`), as in `x_ungapped_fast.rs`, whose byte
//! table this path scores with and whose statements it keeps in the same order. What changes:
//! * The checks the fast path makes on every call are made once: residue codes below 32 and the
//!   X-drops of every context in `1..=127` for a query block ([`XSentQuery::new`]), codes below 32
//!   and a sentinel at each end for a subject ([`XSentSubject::new`]), word size 3. A block or a
//!   subject that fails a check runs the reference closure.
//! * The walks have no bound test. The reference walks `n` steps at most, where `n` is the room
//!   left in both slices (right) or `min(q_off, s_off) + 1` (left); the position `n` steps away
//!   is just past the end of the slice that sets `n`, and that position holds a sentinel (code 0):
//!   the subject buffer carries one at each end (`aa_seq`), and the query block is copied with one
//!   added at its start and its end. A step on a sentinel scores -128 in the byte table; the score
//!   before a step is never above the best, so the step leaves the best as it is and makes
//!   `best - score >= 128 > dropoff`: the walk stops at step `n` with the best, its length and the
//!   stop position of the reference, which left its loop at `i = n`. Steps before `n` read the
//!   same bytes as the reference (a sentinel among them stops both, as in `x_ungapped_fast.rs`).
//! * The word loop is unrolled for three letters (the same statements and order) and the walks
//!   take two steps per loop.
//! * The score and the step are one `i64` key (item SC2e): after step `i` (from 0) of a walk the
//!   key is `score << 32 - (i + 1)`, before the first step `maxscore << 32`, and a step adds the
//!   matrix's key `(t << 32) - 1` ([`KeyTable`]). With `0 < i + 1 < 2^32` (a walk ends at a
//!   sentinel of a buffer of fewer than `i32::MAX` bytes): `key > best` exactly when the score
//!   passes the best score (on a tie the best stays at the first step, the reference's `>`);
//!   `best - key >= dropoff << 32` exactly when `best_score - score >= dropoff` (the step part of
//!   the difference is in `0..2^32`); `key <= 0` exactly when `score <= 0`; and the best's length
//!   is `-best & 0xffff_ffff` (`i + 1` for a best at step `i`, 0 for none), its score
//!   `(best + length) >> 32`. The walk keeps no offset of the best beside the key. The word loop
//!   is three such steps from 0 without a stop (its `right_d` is the length of its best).
//! * blastp's query block is kept as `u16` codes shifted by 5 (`q << 5`, [`XQueryCode`]), so that a
//!   step's index into the keys is one OR with the subject's code; BLASTX's buffers stay bytes.
//! * No score wraps (a wrapped score could step over a sentinel without stopping): a block on the
//!   path has at most `i32::MAX / 16` letters, the word (`W` letters, at most 4) and the two walks
//!   of one extension read distinct query positions at +11 a step at most (the walks' positions
//!   are distinct, the word's score only decides where they start), so a score stays below
//!   `11 * (len + 4)`, and
//!   a score is never below `best - 255` (a step costs at most 128 and the walk stops once
//!   `best - score` reaches `dropoff <= 127`).
//!
//! BLASTX's seed loops call the same extension, [`two_hit_in`] with `TAIL` 1, on buffers laid out
//! differently (`blastx/x_ungap_sent.rs`, whose header gives the argument for them).
//!
//! A matrix other than BLOSUM62 (item SC2c, [`XSentQuery::new_of`]) takes the same walks with its
//! byte table (`x_ungapped_fast::matrix_table`). The argument holds with the matrix's largest score
//! `M` for 11 and the table's -128 for the sentinel: the path takes a matrix whose table gives the
//! sentinel -128 against every code and whose `M` is at most 31, and a block of at most
//! `i32::MAX / 32` letters, so a score stays below `31 * (len + 4)`.
//!
//! In a replay of the closure on 4.3 million captured candidates of an OrthoFinder job (line F,
//! `v4-F/results/s1/p2`, arm V6) every result equalled the reference's, at 204.7 instead of 264.7
//! cycles per candidate. The key walks (item SC2e, arm K16) replayed on that capture and on the
//! candidates of BLOSUM45, BLOSUM50, BLOSUM90 and PAM250 (39 million in all) gave every result of
//! the reference at 0.89 to 0.93 of the time of the walks before them (178 instead of 199 cycles
//! per BLOSUM50 candidate, 472 instead of 648 instructions).

use super::extension::{BlastpTwoHitUngappedResult, BlastpUngappedData};
use super::x_ungapped_fast::Table;
// The key walks (`walk`, `best_of`), their keys (`KeyTable`) and the query codes they read
// (`XQueryCode`) are in algorithm/common (`x_key_walk.rs`), where TBLASTX's sentinel walks take
// them too.
use crate::algorithm::common::x_key_walk::{best_of, walk, KEY_TABLE_LEN};
pub(crate) use crate::algorithm::common::x_key_walk::{KeyTable, XQueryCode};
use std::sync::OnceLock;

// The keys (`KeyTable`, in algorithm/common) cover the codes below `CODES`.
const _: () = assert!(KEY_TABLE_LEN == (CODES as usize) * (CODES as usize));

/// The keys of the byte table `table` (its first 32 x 32 codes).
// No NCBI counterpart: the reference's scores in LOSAT's form (module comment).
pub(crate) fn key_table(table: &Table) -> Box<KeyTable> {
    let mut keys = Box::new([0i64; KEY_TABLE_LEN]);
    for (k, &t) in keys.iter_mut().zip(table.iter()) {
        *k = ((t as i64) << 32) - 1;
    }
    keys
}

/// BLOSUM62's keys, from its scores as `x_ungapped_fast::build_table` takes them (-128 for
/// `BLAST_SCORE_MIN`), built in place (no byte table beside them); `None` if a score does not fit
/// a byte.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 `matrix[q[i]][s[i]]` (the scores the reference walks add).
pub(crate) fn blosum62_keys() -> Option<Box<KeyTable>> {
    let mut keys = Box::new([0i64; KEY_TABLE_LEN]);
    for q in 0..CODES {
        for c in 0..CODES {
            let v = crate::utils::matrix::blosum62_score_ncbistdaa_direct(q, c);
            let t = if v == crate::utils::matrix::BLAST_SCORE_MIN {
                -128
            } else if (-127..=127).contains(&v) {
                v
            } else {
                return None;
            };
            keys[(q as usize) << 5 | c as usize] = ((t as i64) << 32) - 1;
        }
    }
    Some(keys)
}

/// `[0, query.., 0]` with each code shifted by 5 (module comment).
fn padded_rows(query: &[u8]) -> Vec<u16> {
    let mut padded = Vec::with_capacity(query.len() + 2);
    padded.push(0);
    padded.extend(query.iter().map(|&c| u16::from(c) << 5));
    padded.push(0);
    padded
}

/// Codes below this index the table (`q << 5 | s`).
const CODES: u8 = 32;
/// The only word size blastp's path takes ([`XSentQuery::new`]); BLASTX's takes 2 to 4, as the
/// instance `W` of [`two_hit_in`] (`blastx/x_ungap_sent.rs`).
const WORD_SIZE: usize = 3;
/// Largest X-drop the sentinel stop is exact for (see the module comment).
const MAX_DROPOFF: i32 = 127;
/// Longest query block on the path: no score of a walk wraps (see the module comment).
const MAX_BLOCK_LEN: usize = (i32::MAX / 16) as usize;
const _: () = assert!(11 * (MAX_BLOCK_LEN as i64 + 4) < i32::MAX as i64);
/// Longest query block on the path for a matrix other than BLOSUM62, whose largest score is at
/// most 31 (`MatrixTable::sent_table`): no score of a walk wraps. BLASTX's query batches of
/// another matrix take the same bound (`blastx/x_ungap_sent.rs`, item SC6b).
pub(crate) const MAX_BLOCK_LEN_OF: usize = (i32::MAX / 32) as usize;
const _: () = assert!(31 * (MAX_BLOCK_LEN_OF as i64 + 4) < i32::MAX as i64);

struct State {
    /// `LOSAT_X_BPUNGAPSENT`.
    on: bool,
    /// BLOSUM62's keys.
    keys: Option<Box<KeyTable>>,
}

fn state() -> &'static State {
    static STATE: OnceLock<State> = OnceLock::new();
    STATE.get_or_init(|| State {
        // `LOSAT_X_BPUNGAPSENT` is a strict-set switch.
        on: crate::utils::xswitch::on("LOSAT_X_BPUNGAPSENT"),
        keys: blosum62_keys(),
    })
}

/// Whether the switch is on.
// No NCBI counterpart: chooses between two LOSAT code paths with the same result.
pub(crate) fn on() -> bool {
    state().on
}

/// A query block made ready for [`two_hit`]: a copy with a sentinel added at each end.
pub(crate) struct XSentQuery {
    /// `[0, query.., 0]`, each code shifted by 5 ([`XQueryCode`]).
    padded: Vec<u16>,
    keys: &'static KeyTable,
}

impl XSentQuery {
    /// `None` when the switch is off or the block is outside the path: a code >= 32, an X-drop
    /// outside `1..=127`, a word size other than 3 (`lookup_word_size` is the lookup table's,
    /// `extension_word_size` the one the extension is called with), or more than `i32::MAX / 16`
    /// letters (no score wraps; module comment).
    // No NCBI counterpart: chooses between two LOSAT code paths with the same result.
    pub(crate) fn new(
        query: &[u8],
        x_drops: &[i32],
        lookup_word_size: i32,
        extension_word_size: usize,
    ) -> Option<Self> {
        let state = state();
        if !state.on {
            return None;
        }
        let keys = state.keys.as_deref()?;
        let fits = lookup_word_size == WORD_SIZE as i32
            && extension_word_size == WORD_SIZE
            && x_drops.iter().all(|d| (1..=MAX_DROPOFF).contains(d))
            && query.len() <= MAX_BLOCK_LEN
            && query.iter().fold(0u8, |a, &c| a | c) < CODES;
        if !fits {
            return None;
        }
        Some(Self {
            padded: padded_rows(query),
            keys,
        })
    }
}

impl XSentQuery {
    /// [`XSentQuery::new`] for a matrix other than BLOSUM62 (item SC2c): the walks score with the
    /// matrix's byte table (`x_ungapped_fast::matrix_table`), on the path only where that table
    /// gives the sentinel -128 against every code and the matrix's largest score is at most 31
    /// (`MatrixTable::sent_table`), with the same checks and at most `i32::MAX / 32` letters (no
    /// score wraps: the module comment with 31 for 11).
    // No NCBI counterpart: chooses between two LOSAT code paths with the same result.
    pub(crate) fn new_of(
        matrix: crate::config::ScoringMatrix,
        query: &[u8],
        x_drops: &[i32],
        lookup_word_size: i32,
        extension_word_size: usize,
    ) -> Option<Self> {
        if !state().on {
            return None;
        }
        let keys = keys_of(matrix)?;
        if !fits_of(
            query,
            x_drops,
            lookup_word_size,
            extension_word_size,
            MAX_BLOCK_LEN_OF,
        ) {
            return None;
        }
        Some(Self {
            padded: padded_rows(query),
            keys,
        })
    }
}

/// The keys of another matrix's table for the walks (`MatrixTable::sent_table`), built at the first
/// call for the matrix; `None` where that table is not on the path. BLASTX's walks take them too
/// (`blastx/x_ungap_sent.rs` `XSent::new_of`, item SC6b).
// No NCBI counterpart: chooses between two LOSAT code paths with the same result.
pub(crate) fn keys_of(matrix: crate::config::ScoringMatrix) -> Option<&'static KeyTable> {
    static KEYS: [OnceLock<Option<Box<KeyTable>>>; crate::config::ScoringMatrix::ALL.len()] =
        [const { OnceLock::new() }; crate::config::ScoringMatrix::ALL.len()];
    KEYS[matrix as usize]
        .get_or_init(|| {
            super::x_ungapped_fast::matrix_table(matrix)
                .and_then(|table| table.sent_table())
                .map(key_table)
        })
        .as_deref()
}

/// The checks of [`XSentQuery::new_of`] on a block of at most `max_len` letters.
// No NCBI counterpart: chooses between two LOSAT code paths with the same result.
fn fits_of(
    query: &[u8],
    x_drops: &[i32],
    lookup_word_size: i32,
    extension_word_size: usize,
    max_len: usize,
) -> bool {
    lookup_word_size == WORD_SIZE as i32
        && extension_word_size == WORD_SIZE
        && x_drops.iter().all(|d| (1..=MAX_DROPOFF).contains(d))
        && query.len() <= max_len
        && query.iter().fold(0u8, |a, &c| a | c) < CODES
}

/// A subject made ready for [`two_hit`]: its buffer with the sentinels, checked.
#[derive(Clone, Copy)]
pub(crate) struct XSentSubject<'a> {
    /// `[0, subject.., 0]`.
    aa_seq: &'a [u8],
}

impl<'a> XSentSubject<'a> {
    /// `None` unless `aa_seq` is a subject buffer with a sentinel at each end, no code >= 32
    /// inside and a length within `i32`.
    // No NCBI counterpart: chooses between two LOSAT code paths with the same result.
    #[inline]
    pub(crate) fn new(aa_seq: &'a [u8]) -> Option<Self> {
        let ok = aa_seq.len() >= 2
            && aa_seq.len() < i32::MAX as usize
            && aa_seq[0] == 0
            && aa_seq[aa_seq.len() - 1] == 0
            && aa_seq.iter().fold(0u8, |a, &c| a | c) < CODES;
        ok.then_some(Self { aa_seq })
    }

    /// The buffer, `[0, subject.., 0]`.
    #[inline]
    pub(crate) fn with_sentinels(self) -> &'a [u8] {
        self.aa_seq
    }
}

/// `s_BlastAaExtendTwoHit` for word size 3 on a checked query block and subject (`subject_raw`
/// offsets, as `extend_two_hit_blosum62` takes them): the reference's result, `None` for its
/// early return (a word that does not fit).
///
/// SAFETY: `1 <= dropoff <= 127` (an X-drop that [`XSentQuery::new`] or
/// [`XSentQuery::new_of`] checked).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1155 `s_BlastAaExtendTwoHit`.
#[inline(always)]
pub(crate) unsafe fn two_hit(
    query: &XSentQuery,
    subject: XSentSubject<'_>,
    s_left_off: i32,
    s_right_off: usize,
    q_right_off: usize,
    dropoff: i32,
) -> Option<BlastpTwoHitUngappedResult> {
    two_hit_in::<2, u16, WORD_SIZE>(
        query.keys,
        &query.padded,
        subject.aa_seq,
        s_left_off,
        s_right_off,
        q_right_off,
        dropoff,
    )
}

/// [`two_hit`] on two buffers that start with a sentinel and end with one: the reference's
/// sequences are `query[1..query.len() - TAIL + 1]` and the same of `subject` (`TAIL` 2: blastp's
/// query block and `subject_raw`, without the last sentinel; 1: BLASTX's six-frame query and
/// subject, which keep it), for the word size `W` (the reference's `word_size` argument: blastp 3,
/// BLASTX 2 to 4). A const per caller keeps each caller's instance its own, and a const `W` makes
/// the word loop's length the instance's, chosen once per subject by the caller (never per
/// candidate); nothing else in the function reads `W` (the module comment of
/// `blastx/x_ungap_sent.rs` gives the argument for `W` other than 3).
///
/// SAFETY: `1 <= dropoff <= 127`; both buffers have a sentinel (code 0) at index 0 and at their
/// last index; `table` scores the sentinel -128 against every code, both ways, and with its
/// largest score `M`, `M * (len + 4) < i32::MAX` for the `len` letters of `query` (BLOSUM62's 11
/// and at most `i32::MAX / 16` letters, or `M <= 31` and at most `i32::MAX / 32`: module
/// comment); fewer than `i32::MAX` bytes in `subject`; `TAIL` is 1 or 2; and `W` is 1 to 4.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1155 `s_BlastAaExtendTwoHit`.
#[inline(always)]
pub(crate) unsafe fn two_hit_in<const TAIL: usize, Q: XQueryCode, const W: usize>(
    keys: &KeyTable,
    query: &[Q],
    subject: &[u8],
    s_left_off: i32,
    s_right_off: usize,
    q_right_off: usize,
    dropoff: i32,
) -> Option<BlastpTwoHitUngappedResult> {
    debug_assert!((1..=MAX_DROPOFF).contains(&dropoff));
    debug_assert!(TAIL == 1 || TAIL == 2);
    debug_assert!((1..=4).contains(&W));
    let qlen = query.len() - TAIL;
    let slen = subject.len() - TAIL;
    // The early return of the reference wrapper (a word that does not fit).
    if q_right_off + W > qlen || s_right_off + W > slen {
        return None;
    }
    let tab = keys.as_ptr();
    // offset 0 of the reference's sequences; one sentinel before each
    let qb = query.as_ptr().add(1);
    let sb = subject.as_ptr().add(1);
    let mut q_right_off = q_right_off as i32;
    let mut s_right_off = s_right_off as i32;

    // the word loop of `W` letters (inside both sequences: checked above), on keys from 0: its
    // best is `left_score` and the best's length `right_d` (module comment)
    let mut key = 0i64;
    let mut best = 0i64;
    let qw = qb.add(q_right_off as usize);
    let sw = sb.add(s_right_off as usize);
    for i in 0..W {
        key += *tab.add((*qw.add(i)).row() | *sw.add(i) as usize);
        if key > best {
            best = key;
        }
    }
    let right_d = best_of(best).1 as i32;
    q_right_off += right_d;
    s_right_off += right_d;

    // left: from (q_right_off - 1, s_right_off - 1) down; no step when either is -1
    let (left_score, left_d) = if q_right_off == 0 || s_right_off == 0 {
        (0, 0)
    } else {
        // SAFETY: the query block and the subject have a sentinel before offset 0.
        let (best, len, _) = walk::<false, Q>(
            tab,
            qb.offset(q_right_off as isize - 1),
            sb.offset(s_right_off as isize - 1),
            dropoff,
            0,
        );
        (best, len as i32)
    };

    let mut right_extend = false;
    let mut s_last_off = s_right_off;
    let mut right_score = 0i32;
    let mut right_d = 0i32;
    if left_d >= (s_right_off - s_left_off) {
        right_extend = true;
        // SAFETY: with TAIL 2, q_right_off <= qlen and s_right_off <= slen, and both have a
        // sentinel at offset qlen / slen. With TAIL 1 the last sentinel is at offset qlen - 1 /
        // slen - 1, and the walk starts at or before it: the word ends at that offset at most, and
        // a word whose last letter is a sentinel has right_d < W (that letter's step scores -128,
        // so its key is below the key before it, which is at most the best: a sentinel step is
        // never the best, whatever `W` and the other letters' scores, and the table gives the
        // sentinel -128 against every code), so the start is past it only when it is not in the
        // word.
        let (best, len, end) = walk::<true, Q>(
            tab,
            qb.add(q_right_off as usize),
            sb.add(s_right_off as usize),
            dropoff,
            left_score,
        );
        (right_score, right_d, s_last_off) = (best, len as i32, s_right_off + end as i32);
    }

    Some(BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_right_off - left_d,
            s_start: s_right_off - left_d,
            length: left_d + right_d,
            score: left_score.max(right_score),
        },
        right_extend,
        s_last_off,
    })
}

// PROBE (not for merge; LOSAT_SPDBP1, line SPD-BP, DESIGN_BP1 §3 P1): a cell's candidates in two
// passes. Pass A, for each candidate of a chunk of `X_CAND_CHUNK`: the entry's `last_hit` and
// `diff`, the context, the frame test, the bound test of `two_hit_in`, its word loop and, with
// `K`, the first `K` keys of both walks, into a record. Pass B, in the candidates' order: the
// walks, the cutoff, `save` and the entry's update, as `x_candidate_sent!` (blastp's
// `prelim_kernel.rs`) does them for one candidate. Why the outcome is the closure's: pass A reads
// the entry the closure would read (the candidates of a cell have distinct entries, and a
// candidate's pass B writes only its own); the word loop, the context and the keys read buffers
// and tables nothing writes; a key read ahead at a position clamped at the sentinel is never added
// (a walk stops at its first sentinel step, before which the clamped and the real positions are
// the same); the adds and compares are the same integer operations in the same order; and pass B
// saves and writes in the candidates' order.

use super::x_seed_fused::{XCandDiag, XCands, X_CAND_CHUNK};
use crate::algorithm::tblastx::blast_extend::DiagStruct;

/// PROBE (LOSAT_SPDBP1): a record of a candidate that pass B extends with the left walk.
const REC_LEFT: u32 = 0;
/// PROBE (LOSAT_SPDBP1): a record extended without a left walk (an offset at 0).
const REC_NO_LEFT: u32 = 1;
/// PROBE (LOSAT_SPDBP1): a record whose context's frame test failed (the entry's `last_hit` is
/// set in pass B).
const REC_FRAME: u32 = 2;
/// PROBE (LOSAT_SPDBP1): a record whose word does not fit (`two_hit_in`'s early return).
const REC_NONE: u32 = 3;
/// PROBE (LOSAT_SPDBP1): the most keys of a walk a record holds.
const REC_KEYS: usize = 4;

/// PROBE (LOSAT_SPDBP1): a candidate's record between the passes (64 bytes).
#[derive(Clone, Copy, Default)]
#[repr(C, align(64))]
pub(crate) struct XCandRec {
    /// The query offset.
    q: i32,
    /// The entry's index.
    coord: u32,
    /// `REC_*`.
    kind: u32,
    s_left_off: i32,
    dropoff: i32,
    cutoff: i32,
    /// After the word loop.
    q_right_off: i32,
    s_right_off: i32,
    /// The high halves of the keys of the first steps of the left walk (positions clamped at the
    /// sentinel before offset 0).
    left: [i32; REC_KEYS],
    /// The same for the right walk (clamped at the sentinel after the last offset).
    right: [i32; REC_KEYS],
}

const _: () = assert!(std::mem::size_of::<XCandRec>() == 64);

/// PROBE (LOSAT_SPDBP1): a chunk of records.
pub(crate) type XCandRecs = [XCandRec; X_CAND_CHUNK];

// No NCBI counterpart: the key of the module comment from its high half.
/// PROBE (LOSAT_SPDBP1): the key whose high half is `hi` (every key's low half is all ones: a
/// key is `(t << 32) - 1`).
#[inline(always)]
fn key_of(hi: i32) -> i64 {
    (i64::from(hi) << 32) | 0xffff_ffff
}

/// PROBE (LOSAT_SPDBP1): [`walk`] with the keys of its first `K` steps given (`pre`), read in
/// pass A: the same steps, compares and stop, so the same result.
///
/// SAFETY: as [`walk`]; `pre[i]` is the key of step `i` wherever the walk takes that step.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 and 886-921 (as `walk`).
#[inline(always)]
unsafe fn walk_pre<const RIGHT: bool, const K: usize>(
    pre: &[i64; K],
    keys: *const i64,
    qp: *const u16,
    sp: *const u8,
    dropoff: i32,
    maxscore: i32,
) -> (i32, u32, usize) {
    let mut key = (maxscore as i64) << 32;
    let mut best = key;
    let drop = (dropoff as i64) << 32;
    let mut off: isize = 0;
    let dir: isize = if RIGHT { 1 } else { -1 };
    'w: {
        for &k in pre {
            key += k;
            if key > best {
                best = key;
            }
            let stop = if RIGHT {
                key <= 0 || key + drop <= best
            } else {
                key + drop <= best
            };
            if stop {
                break 'w;
            }
            off += dir;
        }
        macro_rules! step {
            ($l:lifetime) => {{
                let row = (*qp.offset(off)).row();
                let sc = *sp.offset(off) as usize;
                key += *keys.add(row | sc);
                if key > best {
                    best = key;
                }
                let stop = if RIGHT {
                    key <= 0 || key + drop <= best
                } else {
                    key + drop <= best
                };
                if stop {
                    break $l;
                }
                off += dir;
            }};
        }
        loop {
            step!('w);
            step!('w);
        }
    }
    let (best, len) = best_of(best);
    (best, len, off.unsigned_abs())
}

/// PROBE (LOSAT_SPDBP1): the closure `x_candidate_sent!` (blastp's `prelim_kernel.rs`) as a
/// value: `ctx` the context of a query offset and its frame base, `save` the init HSP's save
/// (`blastp_save_init_hsp` with q_start, s_start, q_off, s_off, length, score). `x_drops` must be
/// the X-drops `query` was checked with ([`XSentQuery::new`]).
pub(crate) struct XSentCands<'a, Ctx, Save> {
    pub(crate) query: &'a XSentQuery,
    pub(crate) subject: XSentSubject<'a>,
    pub(crate) ctx: Ctx,
    pub(crate) x_drops: &'a [i32],
    pub(crate) cutoffs: &'a [i32],
    pub(crate) save: Save,
    pub(crate) subject_diag_offset: i32,
    pub(crate) word_size: i32,
}

impl<Ctx, Save> XSentCands<'_, Ctx, Save>
where
    Ctx: Fn(i32) -> (usize, i32),
    Save: FnMut(i32, i32, i32, i32, i32, i32),
{
    /// Pass A of the candidate `q` (module comment above).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:560,566-573 and 1089-1112
    // (the closure's context test and `two_hit_in` up to its walks)
    #[inline(always)]
    fn pass_a<const K: usize>(&self, q: i32, s: i32, diag: &XCandDiag<'_>, rec: &mut XCandRec) {
        let coord = diag.coord(q, s);
        // SAFETY: a value of `coord`.
        let entry = unsafe { diag.get(coord) };
        let last_hit = entry.last_hit().wrapping_sub(diag.diag_offset);
        let diff = s.wrapping_sub(last_hit);
        rec.q = q;
        rec.coord = coord as u32;
        let (ctx_idx, frame_base) = (self.ctx)(q);
        if (q.wrapping_sub(diff) as u32) < frame_base as u32 {
            rec.kind = REC_FRAME;
            return;
        }
        let x_drop = self.x_drops[ctx_idx];
        let cutoff = self.cutoffs[ctx_idx];
        let s_left_off = last_hit + self.word_size;
        let s_right_off = usize::try_from(s)
            .expect("NCBI BLAST two-hit subject offset must be non-negative");
        let q_right_off =
            usize::try_from(q).expect("NCBI BLAST two-hit query offset must be non-negative");
        debug_assert!((1..=MAX_DROPOFF).contains(&x_drop));
        let query = &self.query.padded;
        let subject = self.subject.aa_seq;
        let qlen = query.len() - 2;
        let slen = subject.len() - 2;
        if q_right_off + WORD_SIZE > qlen || s_right_off + WORD_SIZE > slen {
            rec.kind = REC_NONE;
            return;
        }
        let tab = self.query.keys.as_ptr();
        // SAFETY: as in `two_hit_in`: the word is inside both sequences (checked above), each
        // buffer has a sentinel before offset 0 and at offset qlen / slen, and the keys read
        // ahead are at positions clamped to those sentinels.
        unsafe {
            let qb = query.as_ptr().add(1);
            let sb = subject.as_ptr().add(1);
            let qw = qb.add(q_right_off);
            let sw = sb.add(s_right_off);
            let mut key = 0i64;
            let mut best = 0i64;
            for i in 0..WORD_SIZE {
                key += *tab.add((*qw.add(i)).row() | *sw.add(i) as usize);
                if key > best {
                    best = key;
                }
            }
            let right_d = best_of(best).1 as i32;
            let qr = q_right_off as i32 + right_d;
            let sr = s_right_off as i32 + right_d;
            rec.kind = if qr == 0 || sr == 0 {
                REC_NO_LEFT
            } else {
                REC_LEFT
            };
            rec.s_left_off = s_left_off;
            rec.dropoff = x_drop;
            rec.cutoff = cutoff;
            rec.q_right_off = qr;
            rec.s_right_off = sr;
            for i in 0..K {
                let ql = (qr - 1 - i as i32).max(-1) as isize;
                let sl = (sr - 1 - i as i32).max(-1) as isize;
                rec.left[i] =
                    (*tab.add((*qb.offset(ql)).row() | *sb.offset(sl) as usize) >> 32) as i32;
                let qh = (qr + i as i32).min(qlen as i32) as usize;
                let sh = (sr + i as i32).min(slen as i32) as usize;
                rec.right[i] = (*tab.add((*qb.add(qh)).row() | *sb.add(sh) as usize) >> 32) as i32;
            }
        }
    }

    /// Pass B of the record `rec` (module comment above); with `REG` the first two keys of the
    /// right walk are loaded before the left walk.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1113-1155 and 588-606
    // (`two_hit_in`'s walks and the closure's save and entry update)
    #[inline(always)]
    fn pass_b<const K: usize, const REG: bool>(
        &mut self,
        s: i32,
        diag: &mut XCandDiag<'_>,
        rec: &XCandRec,
    ) {
        match rec.kind {
            REC_FRAME => {
                // SAFETY: a value of `coord`.
                unsafe { diag.at(rec.coord as usize) }
                    .set_last_hit(s + self.subject_diag_offset);
                return;
            }
            REC_NONE => return,
            _ => {}
        }
        let tab = self.query.keys.as_ptr();
        let qr = rec.q_right_off;
        let sr = rec.s_right_off;
        let dropoff = rec.dropoff;
        let reg = if REG { K.min(2) } else { 0 };
        let mut right_pre = [0i64; K];
        for (i, k) in right_pre.iter_mut().enumerate().take(reg) {
            // SAFETY: a field of a record.
            *k = key_of(unsafe { std::ptr::read_volatile(&rec.right[i]) });
        }
        // SAFETY: `two_hit_in`'s (pass A checked the word's bounds; `XSentQuery::new` the
        // X-drops; the buffers end in sentinels).
        unsafe {
            let qb = self.query.padded.as_ptr().add(1);
            let sb = self.subject.aa_seq.as_ptr().add(1);
            let (left_score, left_d) = if rec.kind == REC_NO_LEFT {
                (0, 0)
            } else {
                let mut left_pre = [0i64; K];
                for (k, &hi) in left_pre.iter_mut().zip(&rec.left) {
                    *k = key_of(hi);
                }
                let (best, len, _) = walk_pre::<false, K>(
                    &left_pre,
                    tab,
                    qb.offset(qr as isize - 1),
                    sb.offset(sr as isize - 1),
                    dropoff,
                    0,
                );
                (best, len as i32)
            };
            let mut right_extend = false;
            let mut s_last_off = sr;
            let mut right_score = 0i32;
            let mut right_d = 0i32;
            if left_d >= (sr - rec.s_left_off) {
                right_extend = true;
                for (k, &hi) in right_pre.iter_mut().zip(&rec.right).skip(reg) {
                    *k = key_of(hi);
                }
                let (best, len, end) = walk_pre::<true, K>(
                    &right_pre,
                    tab,
                    qb.add(qr as usize),
                    sb.add(sr as usize),
                    dropoff,
                    left_score,
                );
                (right_score, right_d, s_last_off) = (best, len as i32, sr + end as i32);
            }
            let score = left_score.max(right_score);
            if score >= rec.cutoff {
                (self.save)(qr - left_d, sr - left_d, rec.q, s, left_d + right_d, score);
            }
            let entry = diag.at(rec.coord as usize);
            if right_extend {
                entry.set_flag(1);
                entry.set_last_hit(s_last_off - (self.word_size - 1) + self.subject_diag_offset);
            } else {
                entry.set_last_hit(s + self.subject_diag_offset);
            }
        }
    }

    /// The candidates `qs` in chunks of records: pass A for a chunk, then pass B for it; with
    /// `PIPE` pass A of the next candidate before pass B of each.
    #[inline(always)]
    fn cell_in<const K: usize, const REG: bool, const PIPE: bool>(
        &mut self,
        qs: &[i32],
        s: i32,
        diag: &mut XCandDiag<'_>,
        recs: &mut XCandRecs,
    ) {
        for chunk in qs.chunks(X_CAND_CHUNK) {
            let recs = &mut recs[..chunk.len()];
            if PIPE {
                self.pass_a::<K>(chunk[0], s, diag, &mut recs[0]);
                for k in 0..chunk.len() {
                    if k + 1 < chunk.len() {
                        self.pass_a::<K>(chunk[k + 1], s, diag, &mut recs[k + 1]);
                    }
                    self.pass_b::<K, REG>(s, diag, &recs[k]);
                }
            } else {
                for (&q, rec) in chunk.iter().zip(recs.iter_mut()) {
                    self.pass_a::<K>(q, s, diag, rec);
                }
                for rec in recs.iter() {
                    self.pass_b::<K, REG>(s, diag, rec);
                }
            }
        }
    }
}

impl<Ctx, Save> XCands for XSentCands<'_, Ctx, Save>
where
    Ctx: Fn(i32) -> (usize, i32),
    Save: FnMut(i32, i32, i32, i32, i32, i32),
{
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:560,566-573,588-591,596-606 (as `x_candidate_sent!`)
    #[inline(always)]
    fn one(
        &mut self,
        query_offset: i32,
        subject_offset: i32,
        last_hit: i32,
        diff: i32,
        diag_entry: &mut DiagStruct,
    ) {
        let (ctx_idx, frame_base) = (self.ctx)(query_offset);
        if (query_offset.wrapping_sub(diff) as u32) < frame_base as u32 {
            diag_entry.set_last_hit(subject_offset + self.subject_diag_offset);
            return;
        }
        let x_drop = self.x_drops[ctx_idx];
        let cutoff = self.cutoffs[ctx_idx];
        let s_left_off = last_hit + self.word_size;
        let s_right_off = usize::try_from(subject_offset)
            .expect("NCBI BLAST two-hit subject offset must be non-negative");
        let q_right_off = usize::try_from(query_offset)
            .expect("NCBI BLAST two-hit query offset must be non-negative");
        // SAFETY: x_drop is a context's X-drop, which `XSentQuery::new` checked.
        let extended = unsafe {
            two_hit(
                self.query,
                self.subject,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            )
        };
        let Some(ungapped_hit) = extended else {
            return;
        };
        if ungapped_hit.ungapped_data.score >= cutoff {
            (self.save)(
                ungapped_hit.ungapped_data.q_start,
                ungapped_hit.ungapped_data.s_start,
                query_offset,
                subject_offset,
                ungapped_hit.ungapped_data.length,
                ungapped_hit.ungapped_data.score,
            );
        }
        if ungapped_hit.right_extend {
            diag_entry.set_flag(1);
            diag_entry.set_last_hit(
                ungapped_hit.s_last_off - (self.word_size - 1) + self.subject_diag_offset,
            );
        } else {
            diag_entry.set_last_hit(subject_offset + self.subject_diag_offset);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:560,566-573,588-606,1089-1155 (the closure per candidate, in two passes)
    #[inline(always)]
    fn cell<const ARM: u8>(
        &mut self,
        qs: &[i32],
        s: i32,
        diag: &mut XCandDiag<'_>,
        recs: &mut XCandRecs,
    ) {
        match ARM {
            1 => self.cell_in::<0, false, false>(qs, s, diag, recs),
            2 | 5 => self.cell_in::<4, true, false>(qs, s, diag, recs),
            3 => self.cell_in::<4, true, true>(qs, s, diag, recs),
            4 => self.cell_in::<2, true, false>(qs, s, diag, recs),
            _ => unreachable!("LOSAT_SPDBP1 arm {ARM}"),
        }
    }
}

#[cfg(test)]
#[path = "x_ungapped_sent_tests.rs"]
mod tests;
