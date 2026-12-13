//! EXPERIMENT (LOSAT_X_TBXHITBF): the hit loop of a unit of the unit path
//! (x_pair_par.rs `scan_unit`, x_tbx_extbatch.rs `scan_unit_batched`, and the scan in slices of
//! LOSAT_X_TBXQSLICE, x_tbx_qslice.rs `scan_unit_sliced`) with the too-far and overlap outcomes of
//! the two-hit test taken without a branch. A child module of x_pair_par.rs.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552
//! In the reference loop most hits end in one of these two `continue`s (on AP027131 x AP027133,
//! 80 % too far and 16 % overlap), and which one is taken depends on the data: the too-far test
//! was mispredicted 0.14 times per hit there (v4-R6 REPORT, workstation). `x_hits_bf` computes
//! both tests from one subtraction and writes the cell's next value, chosen without a branch:
//! `s + window` (too far) or the value it read (overlap: the same value back). A flag-1 cell or a
//! hit that passes both tests (a candidate) goes to the per-hit body of the scan (`x_hit`, or
//! `x_hit_batched`), a branch that is rarely taken. The loop walks the batch by pointer, and the
//! prefetch of LOSAT_X_TBXPREFETCH (`PF`) reads the entry `X_PREFETCH_AHEAD` ahead without a bound
//! test (the offset-pair vector has that many entries more; `scan_unit_hits`).
//!
//! Why the result is that of the reference loop. Let L be a cell's `last_hit` (the 31-bit field,
//! sign-extended) and s the hit's subject offset. A unit's table starts at raw 0 with
//! `diag_offset == window` (x_pair_par.rs module doc, item 1), so in the flag-0 branch
//! `diff = s - L + window`, and in exact integers
//! - too far: `diff >= window` <=> `s - L >= 0`;
//! - overlap: `diff < wordsize` <=> `s - L < wordsize - window`;
//! - otherwise `0 <= diff - wordsize < window - wordsize`, the candidate.
//!
//! The rule `fits` (checked per unit): `1 <= wordsize < window` and chunk length + window < 2^29.
//! Every s is below the chunk length. Every value a unit stores with flag 0 is 0 (the fresh cell)
//! or `s + window` (too far, the flag reset, the context check, an extension without a right
//! extension), so a flag-0 cell holds L in [0, 2^29) as its raw word (bit 31 clear), with nothing
//! cut by the 31-bit field. The values stored with flag 1 (a right extension; LOSAT_X_TBXEXTBATCH's
//! pending marks) are never decoded here: the sign of the raw word sends them to the per-hit body
//! first. So for a flag-0 cell `d = s - raw` (wrapping i32) is exactly s - L, |d| < 2^29, and with
//! `k = window - wordsize` (in [1, 2^29)) `t = d + k` is exactly `diff - wordsize`, in
//! (-2^29, 2^30):
//! - too far <=> `d >= 0`;
//! - overlap <=> `t < 0`;
//! - candidate <=> `0 <= t < k` <=> `t as u32 < k`: a negative t is 2^31 or more as u32.
//!
//! The reference's too-far write stores `s + diag_offset` truncated to 31 bits with the flag kept
//! (0); `s + window` is below 2^29, so the raw word `s + window` is that value. The overlap path
//! writes back the word it read. A flag-1 cell or a candidate goes to the per-hit body unchanged,
//! which then reads and writes the cell as in the reference. The loop reads and writes only the cell
//! of the hit at hand, after every call of the per-hit body for the hits before it, and keeps no
//! cell value across such a call (the batched body writes other cells too: it resolves held-back
//! extensions, x_tbx_extbatch.rs). So every cell goes through the reference's states in scan order,
//! every call of the per-hit body sees the table the loop before the switch gives it, and the init
//! HSPs are saved by the same calls in the same order. The scan in slices (x_tbx_qslice.rs) runs the
//! slices of a unit one after the other on the unit's one table, set up as `scan_unit` sets it up
//! (the group's bounds: the same `lo` and width) and not cleared between slices; its hits are those
//! of the unit's chunk, so the above holds for them in the order the slices give them, against the
//! scan in slices with the reference loop. A unit outside `fits` runs the reference loop, which
//! keeps the 31-bit field's truncation (memory `losat-no-ncbi-bug-reproduction`, 2026-10-12); the
//! batch guard `last_hit_fits` already keeps the units of the unit path inside it.
//!
//! The rule: the switch is in the strict set (on unless `LOSAT_X_TBXHITBF` is `0`);
//! the probes of LOSAT_TIMING / LOSAT_X_STATS run the
//! reference loop (they count every outcome).
//!
//! LOSAT_X_TBXHITSTEP (in the strict set; `=0` runs the loop before it, `x_hits_before`): the loop
//! runs as `x_hits_steps`. A function `x_hits_run` takes the hits by `x_hit_step`, two a step, up to
//! the first one for the per-hit body and returns it; the caller runs the per-hit body on it and
//! goes on after it, so the per-hit body is called from one place. `x_hit_step` writes a flag-0
//! cell's next value before the candidate test: with the raw word L and s both in [0, 2^29),
//! `s >= raw` (unsigned) is d >= 0, so the value is `s + window` (too far) or the word read; a
//! candidate has d in [-k, 0), so its cell gets back the word it held before it goes to the per-hit
//! body as above (a flag-1 cell goes there before any write). An unmasked cell's address comes
//! from 64-bit offsets: `lo` is q_min - (s_len - 1) of the unit for its lowest query offset q_min,
//! below 2^31 (x_pair_par.rs `XCells::lowest_diagonal`), and s_len is below 2^29 (`fits`), so as an
//! i32 `lo` is that exact value, and q - s - lo in exact integers is the cell the 32-bit wrapping
//! gives, in [0, width); the table's address minus `lo` cells, plus q - s, is the cell's address
//! (`x_entry`; on wasm32 `isize` has 32 bits, q - s does not wrap and the address wraps to the same
//! place). Each cell gets the same reads and writes, and the per-hit body the same calls in the same
//! order, so the same states and calls as above. On the workstation's Ice Lake cores the hit loop
//! is issue-bound: the cell's address in 32 bits (two instructions more), the candidate compare
//! that the select could not share (LLVM repeats it in the block after the branch) and the loop's
//! count and branch once per hit took about 4 of 20 issue slots per hit.
//!
//! On wasm32 (LOSAT Web) the loop before LOSAT_X_TBXHITSTEP runs as `x_hits_bf_split`: a function
//! of its own, `x_hits_bf_run`, takes the hits up to the first one for the per-hit body (flag 1 or
//! a candidate) and returns it with its cell not written; the caller runs the per-hit body on it
//! and goes on after it. The same reads and writes of the cells and the same calls of the per-hit
//! body, in the same order (the caller reads that hit and computes its cell a second time), so the
//! same states and calls as above. V8's optimized code (TurboFan) kept the table, the bounds and
//! the loop pointer of the one loop in stack slots (the inlined per-hit body needs every register)
//! and read or wrote six of them for every hit; no value of `x_hits_bf_run`'s loop lives across a
//! call. Native builds keep the one loop there (`x_hits_one`). `x_hits_run` is such a function on
//! wasm32 too, and inlined natively.

use super::x_tbx_qslice::XSliced;
use super::*;

/// `fits`: chunk length + window stays below this (2^29; module doc).
const X_HITBF_LIMIT: i64 = 1 << 29;

// No NCBI counterpart: which hit loop the units of the unit path use (scheduling only). Read once
// per process, as the other modes of x_pair_par.rs.
/// LOSAT_X_TBXHITBF: a strict-set switch (`utils/xswitch.rs`).
fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXHITBF"))
}

// No NCBI counterpart: the range in which `x_hits_bf` takes the reference's outcomes (module doc).
/// Whether a unit with a subject chunk of `chunk_length` letters may run `x_hits_bf`:
/// `1 <= wordsize < window` and `chunk_length + window < 2^29`.
pub(super) fn fits(chunk_length: usize, window: i32, wordsize: i32) -> bool {
    wordsize >= 1
        && window > wordsize
        && chunk_length < X_HITBF_LIMIT as usize
        && (chunk_length as i64) + (window as i64) < X_HITBF_LIMIT
}

// No NCBI counterpart: the switch `on` for one unit (module doc).
/// Whether a unit runs the branch-free loop: the switch is on and the unit is inside `fits`
/// (otherwise the reference loop).
fn unit_bf(on: bool, chunk_length: usize, window: i32, wordsize: i32) -> bool {
    if !on {
        return false;
    }
    let inside = fits(chunk_length, window, wordsize);
    crate::utils::xreach::x_reach!("LOSAT_X_TBXHITBF", inside);
    inside
}

// No NCBI counterpart: records that a batch left with the reference loop (the unit path does not
// run for it) has the switch on and does not use it (`LOSAT_X_REACH`).
/// LOSAT_X_TBXHITBF: a batch the unit path does not take runs the reference loop.
pub(super) fn x_reach_not_taken() {
    if on() {
        crate::utils::xreach::x_reach!("LOSAT_X_TBXHITBF", false);
    }
}

// No NCBI counterpart: which form of the branch-free loop runs (scheduling only). Read once per
// process, as `on`, and per unit by the dispatches below.
/// LOSAT_X_TBXHITSTEP: a strict-set switch (`utils/xswitch.rs`).
fn steps_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXHITSTEP"))
}

/// LOSAT_X_TBXHITSTEP: the hits of a step of `x_hits_run` (one count and one loop branch a step).
const X_HIT_STEP: usize = 2;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-552 (module doc)
// The hit loop of `scan_unit` over one batch: with `STEP` `x_hits_steps` (LOSAT_X_TBXHITSTEP),
// else the loop before it (`x_hits_before`). `STEP` is a parameter of the scan's instance, chosen
// per unit (`scan_unit_or_bf` and the other dispatches below), so that each instance holds one loop.
/// The two-hit test of the `n` hits at `pairs` on the unit table at `diag_ptr` (cell of a hit
/// (q, s): `cells.cell(q, s)`, q - s - lo or, with LOSAT_X_TBXUNITMASK, that masked), with
/// `rare(cell, q, s)` for a hit whose cell has flag 1 or that passes the test; `PF` prefetches the
/// cell of the hit `X_PREFETCH_AHEAD` entries ahead (x86-64).
///
/// SAFETY: `pairs` points to `n` entries, and with `PF` to `X_PREFETCH_AHEAD` initialized entries
/// after them; every hit's cell is below `width`, the length of the table `diag_ptr` points into;
/// `fits(chunk length, window, wordsize)` holds, every subject offset is below the chunk length and
/// every flag-0 cell holds a value the unit stored (module doc); with `XUnmasked`, every hit's
/// q - s - `cells.lowest_diagonal()` in exact integers is its cell (so it is for a unit's hits:
/// module doc); `rare` writes only cells of the table, values the unit's per-hit body stores (the
/// loop keeps no cell value across a call).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) unsafe fn x_hits_bf<C: XCells, const PF: bool, const STEP: bool>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    rare: impl FnMut(usize, u32, u32),
) {
    if STEP {
        // SAFETY: the caller's bounds, passed on.
        unsafe { x_hits_steps::<C, PF>(diag_ptr, pairs, n, cells, width, window, wordsize, rare) }
    } else {
        // SAFETY: as above.
        unsafe { x_hits_before::<C, PF>(diag_ptr, pairs, n, cells, width, window, wordsize, rare) }
    }
}

// No NCBI counterpart (scheduling only): the loop of `x_hits_bf` before LOSAT_X_TBXHITSTEP
// (`LOSAT_X_TBXHITSTEP=0`): natively the one loop `x_hits_one`.
/// `x_hits_bf` with the loop before LOSAT_X_TBXHITSTEP.
///
/// SAFETY: as `x_hits_bf`.
#[cfg(not(target_arch = "wasm32"))]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hits_before<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    rare: impl FnMut(usize, u32, u32),
) {
    // SAFETY: the caller's bounds, passed on.
    unsafe { x_hits_one::<C, PF>(diag_ptr, pairs, n, cells, width, window, wordsize, rare) }
}

// No NCBI counterpart (scheduling only): the loop of `x_hits_bf` before LOSAT_X_TBXHITSTEP
// (`LOSAT_X_TBXHITSTEP=0`) on wasm32 (LOSAT Web): `x_hits_bf_split`.
/// `x_hits_bf` with the loop before LOSAT_X_TBXHITSTEP (`PF` prefetches on x86-64 only).
///
/// SAFETY: as `x_hits_bf`.
#[cfg(target_arch = "wasm32")]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hits_before<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    rare: impl FnMut(usize, u32, u32),
) {
    // SAFETY: the caller's bounds, passed on.
    unsafe { x_hits_bf_split(diag_ptr, pairs, n, cells, width, window, wordsize, rare) }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-552 (module doc)
// The loop of `x_hits_bf` before LOSAT_X_TBXHITSTEP, native builds: the cell of each hit as there
// (the raw diagonal minus the unit's lowest one), the too-far and overlap outcomes of the flag-0
// branch from one subtraction with the cell's next value selected (module doc), and `rare` for a
// flag-1 cell or a candidate. One constant (`k`) besides the window, so that both can stay in
// registers.
/// `x_hits_bf` as one loop (same arguments, same safety conditions).
///
/// SAFETY: as `x_hits_bf`.
#[cfg(not(target_arch = "wasm32"))]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hits_one<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    mut rare: impl FnMut(usize, u32, u32),
) {
    let window_u = window as u32;
    // window - wordsize, at least 1 (`fits`): the length of the candidate range of diff - wordsize.
    let k = window.wrapping_sub(wordsize) as u32;
    let mut p = pairs;
    // SAFETY: the caller's bound (n entries).
    let end = unsafe { pairs.add(n) };
    while p < end {
        // EXPERIMENT (LOSAT_X_TBXPREFETCH): the cell of the hit X_PREFETCH_AHEAD entries ahead,
        // computed as below; past the batch the entry is a stale one and the address is only
        // prefetched (no architectural effect, `wrapping_add`).
        #[cfg(target_arch = "x86_64")]
        if PF {
            // SAFETY: the caller's bound (X_PREFETCH_AHEAD initialized entries after the n).
            let ahead = unsafe { p.add(X_PREFETCH_AHEAD).read() };
            let cell = cells.cell(ahead.q_off, ahead.s_off);
            // SAFETY: a prefetch never faults.
            unsafe {
                core::arch::x86_64::_mm_prefetch(
                    diag_ptr.wrapping_add(cell) as *const i8,
                    core::arch::x86_64::_MM_HINT_T0,
                )
            };
        }
        // SAFETY: p < end.
        let OffsetPair {
            q_off: query_offset,
            s_off: subject_offset,
        } = unsafe { p.read() };
        // SAFETY: p < end, so p + 1 <= end.
        p = unsafe { p.add(1) };
        // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
        // Unit cell: the raw diagonal minus the unit's lowest one (`XUnmasked`: no mask;
        // LOSAT_X_TBXUNITMASK's `XMasked`: masked to the table).
        let cell = cells.cell(query_offset, subject_offset);
        debug_assert!(cell < width, "unit diagonal outside its table");
        // SAFETY: cell < width (the caller's bound; a masked cell is at most the mask, width - 1).
        let entry = unsafe { diag_ptr.add(cell) };
        // SAFETY: as above.
        let raw = unsafe { (*entry).raw_bits() };
        // s - L and diff - wordsize for a flag-0 cell (module doc); any values for a flag-1 cell,
        // which goes to `rare` below.
        let d = subject_offset.wrapping_sub(raw) as i32;
        let candidate = (d as u32).wrapping_add(k) < k;
        // Dispatch flagged cells or hits passing both distance tests to `rare`.
        if ((raw as i32) < 0) | candidate {
            rare(cell, query_offset, subject_offset);
            continue;
        }
        // Update `last_hit` when outside the window, or keep the existing entry on an overlapping hit.
        let next = if d >= 0 {
            subject_offset.wrapping_add(window_u)
        } else {
            raw
        };
        // SAFETY: as above.
        unsafe { (*entry).set_raw_bits(next) };
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-552 (module doc)
// LOSAT_X_TBXHITSTEP: the loop of `x_hits_bf` as runs of `x_hit_step` (`x_hits_run`, two hits a
// step) and this loop, which calls `rare` for the hit a run stopped at and goes on after it (the
// form of `x_hits_bf_split`).
/// `x_hits_bf` (same arguments, same safety conditions): the same reads and writes of the cells
/// and the same calls of `rare`, in the same order (module doc).
///
/// SAFETY: as `x_hits_bf`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hits_steps<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    mut rare: impl FnMut(usize, u32, u32),
) {
    let window_u = window as u32;
    // window - wordsize, at least 1 (`fits`), as in the loop before.
    let k = window.wrapping_sub(wordsize) as u32;
    // The table's address minus the unit's lowest diagonal, in cells (`x_entry`).
    let base = diag_ptr.wrapping_offset(cells.lowest_diagonal().wrapping_neg());
    // SAFETY: the caller's bound (n entries).
    let end = unsafe { pairs.add(n) };
    let mut p = pairs;
    loop {
        // SAFETY: pairs <= p <= end (the bounds `x_hits_run` keeps).
        p = unsafe { x_hits_run::<C, PF>(diag_ptr, base, p, end, cells, width, window_u, k) };
        if p == end {
            break;
        }
        // SAFETY: p < end: a hit `x_hits_run` left for `rare` (its cell holding the word it held).
        let OffsetPair {
            q_off: query_offset,
            s_off: subject_offset,
        } = unsafe { p.read() };
        // SAFETY: p < end, so p + 1 <= end.
        p = unsafe { p.add(1) };
        // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
        let cell = cells.cell(query_offset, subject_offset);
        debug_assert!(cell < width, "unit diagonal outside its table");
        // Dispatch flagged cells or hits passing both distance tests to `rare`.
        rare(cell, query_offset, subject_offset);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552 (module doc)
// LOSAT_X_TBXHITSTEP: the hits from `p` by `x_hit_step`, `X_HIT_STEP` a step, up to the first one
// for `rare` (`x_hits_steps`). On wasm32 (LOSAT Web) a function of its own, as `x_hits_bf_run`, so
// that no value of its loop lives across a call; natively inlined.
/// From `p` up to `end`: `x_hit_step` on each hit. Returns the first hit whose cell has flag 1 or
/// that passes the test, its cell holding the word it held, or `end`.
///
/// SAFETY: `x_hits_bf`'s conditions for the hits from `p` to `end` (`p <= end`, `base` as in
/// `x_hits_steps`, `window_u` the window, `k` = window - wordsize).
#[allow(clippy::too_many_arguments)]
#[cfg_attr(target_arch = "wasm32", inline(never))]
#[cfg_attr(not(target_arch = "wasm32"), inline(always))]
unsafe fn x_hits_run<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    base: *mut DiagStruct,
    mut p: *const OffsetPair,
    end: *const OffsetPair,
    cells: C,
    width: usize,
    window_u: u32,
    k: u32,
) -> *const OffsetPair {
    // SAFETY: p and end are in the batch (or one past it), p <= end.
    let mut steps = unsafe { end.offset_from(p) } as usize / X_HIT_STEP;
    while steps != 0 {
        for j in 0..X_HIT_STEP {
            // SAFETY: steps >= 1, so the X_HIT_STEP entries from p are below end.
            let at = unsafe { p.add(j) };
            // SAFETY: at < end.
            if !unsafe { x_hit_step::<C, PF>(diag_ptr, base, at, cells, width, window_u, k) } {
                return at;
            }
        }
        // SAFETY: as above, p + X_HIT_STEP <= end.
        p = unsafe { p.add(X_HIT_STEP) };
        steps -= 1;
    }
    while p < end {
        // SAFETY: p < end.
        if !unsafe { x_hit_step::<C, PF>(diag_ptr, base, p, cells, width, window_u, k) } {
            return p;
        }
        // SAFETY: p < end, so p + 1 <= end.
        p = unsafe { p.add(1) };
    }
    end
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552 (module doc)
// LOSAT_X_TBXHITSTEP: one hit of `x_hits_bf`, the flag-0 cell's next value written before the
// candidate test (module doc).
/// The hit at `p`: false for a flag-1 cell (not written) or a candidate (its cell given the word it
/// held); else true, its cell given its next value (`s + window` too far, the word it held on an
/// overlap). `PF` prefetches the cell of the hit `X_PREFETCH_AHEAD` entries ahead (x86-64).
///
/// SAFETY: `x_hits_bf`'s conditions for the hit at `p` (with `PF`, `X_PREFETCH_AHEAD` initialized
/// entries after the batch), `base` as in `x_hits_steps`, `window_u` the window, `k` = window -
/// wordsize.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hit_step<C: XCells, const PF: bool>(
    diag_ptr: *mut DiagStruct,
    base: *mut DiagStruct,
    p: *const OffsetPair,
    cells: C,
    width: usize,
    window_u: u32,
    k: u32,
) -> bool {
    // EXPERIMENT (LOSAT_X_TBXPREFETCH): the cell of the hit X_PREFETCH_AHEAD entries ahead, as in
    // the loop before (a stale entry past the batch is only prefetched).
    #[cfg(target_arch = "x86_64")]
    if PF {
        // SAFETY: the caller's bound (X_PREFETCH_AHEAD initialized entries after the batch).
        let ahead = unsafe { p.add(X_PREFETCH_AHEAD).read() };
        let at = x_entry(diag_ptr, base, cells, ahead.q_off, ahead.s_off);
        // SAFETY: a prefetch never faults.
        unsafe {
            core::arch::x86_64::_mm_prefetch(at as *const i8, core::arch::x86_64::_MM_HINT_T0)
        };
    }
    // SAFETY: the caller's bound.
    let OffsetPair {
        q_off: query_offset,
        s_off: subject_offset,
    } = unsafe { p.read() };
    // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
    let entry = x_entry(diag_ptr, base, cells, query_offset, subject_offset);
    debug_assert!(
        cells.cell(query_offset, subject_offset) < width
            && entry == diag_ptr.wrapping_add(cells.cell(query_offset, subject_offset)),
        "unit diagonal outside its table"
    );
    // SAFETY: the cell is below width (the caller's bound; `x_entry`).
    let raw = unsafe { (*entry).raw_bits() };
    // A flagged cell goes to `rare` unwritten.
    if (raw as i32) < 0 {
        return false;
    }
    // Update `last_hit` when outside the window (s - L >= 0); else keep the existing entry (an
    // overlapping hit, or a candidate, whose s - L is negative too).
    let next = if subject_offset >= raw {
        subject_offset.wrapping_add(window_u)
    } else {
        raw
    };
    // SAFETY: as above.
    unsafe { (*entry).set_raw_bits(next) };
    // Not a candidate: diff - wordsize outside [0, k) (module doc).
    subject_offset.wrapping_sub(raw).wrapping_add(k) >= k
}

// No NCBI counterpart: the address of a hit's cell in `x_hit_step` (module doc).
/// The cell of hit (q, s) in the table at `diag_ptr`: `cells.cell(q, s)` (`XMasked`), or `base`
/// plus q - s in `isize` (`XUnmasked`; `base` the table's address minus the unit's lowest
/// diagonal). Wrapping arithmetic: the address of a stale entry past the batch is only prefetched.
#[inline(always)]
fn x_entry<C: XCells>(
    diag_ptr: *mut DiagStruct,
    base: *mut DiagStruct,
    cells: C,
    query_offset: u32,
    subject_offset: u32,
) -> *mut DiagStruct {
    if C::MASKED {
        diag_ptr.wrapping_add(cells.cell(query_offset, subject_offset))
    } else {
        base.wrapping_offset((query_offset as isize).wrapping_sub(subject_offset as isize))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:510-552 (as `x_hits_bf`)
// No NCBI counterpart for the function boundary (scheduling of the statements of `x_hits_one`
// only): on wasm32 (LOSAT Web) the loop before LOSAT_X_TBXHITSTEP runs as `x_hits_bf_run`, a
// function of its own that takes the hits up to the first one for `rare`, and this loop, which
// calls `rare` for that hit and goes on after it. In the one loop, V8's optimized code (TurboFan)
// kept the table, the bounds and the loop pointer in stack slots and read or wrote six of them for
// every hit, as the inlined per-hit body (`x_hit`, its extension and its calls) needs every
// register. No value of `x_hits_bf_run`'s loop lives across a call: V8 inlines it into this loop and
// unrolls it, without stack slots. Native builds keep the one loop (`x_hits_one`).
/// `x_hits_bf` (same arguments, same safety conditions, without `PF`): the same reads and writes of
/// the cells and the same calls of `rare`, in the same order.
#[cfg(any(target_arch = "wasm32", test))]
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn x_hits_bf_split<C: XCells>(
    diag_ptr: *mut DiagStruct,
    pairs: *const OffsetPair,
    n: usize,
    cells: C,
    width: usize,
    window: i32,
    wordsize: i32,
    mut rare: impl FnMut(usize, u32, u32),
) {
    let window_u = window as u32;
    // window - wordsize, at least 1 (`fits`), as in `x_hits_one`.
    let k = window.wrapping_sub(wordsize) as u32;
    // SAFETY: the caller's bound (n entries).
    let end = unsafe { pairs.add(n) };
    let mut p = pairs;
    loop {
        // SAFETY: pairs <= p <= end (the bounds `x_hits_bf_run` keeps).
        p = unsafe { x_hits_bf_run(diag_ptr, p, end, cells, width, window_u, k) };
        if p == end {
            break;
        }
        // SAFETY: p < end: a hit `x_hits_bf_run` left for `rare` (its cell neither read into a
        // value kept nor written).
        let OffsetPair {
            q_off: query_offset,
            s_off: subject_offset,
        } = unsafe { p.read() };
        // SAFETY: p < end, so p + 1 <= end.
        p = unsafe { p.add(1) };
        // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
        let cell = cells.cell(query_offset, subject_offset);
        debug_assert!(cell < width, "unit diagonal outside its table");
        // Dispatch flagged cells or hits passing both distance tests to `rare`.
        rare(cell, query_offset, subject_offset);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552 (module doc)
// The flag-0 branch's too-far and overlap outcomes of `x_hits_one`, statement for statement, up to
// the first hit that goes to `rare` (`x_hits_bf_split`).
/// From `p` up to `end`: each hit whose cell has flag 0 and that does not pass the test gets the
/// cell's next value (`s + window`, or the word it read), as in `x_hits_one`. Returns the first hit
/// whose cell has flag 1 or that passes the test, its cell not written, or `end`.
///
/// SAFETY: `x_hits_bf`'s conditions for the hits from `p` to `end` (`p <= end`, `window_u` the
/// window, `k` = window - wordsize).
#[cfg(any(target_arch = "wasm32", test))]
#[inline(never)]
unsafe fn x_hits_bf_run<C: XCells>(
    diag_ptr: *mut DiagStruct,
    mut p: *const OffsetPair,
    end: *const OffsetPair,
    cells: C,
    width: usize,
    window_u: u32,
    k: u32,
) -> *const OffsetPair {
    while p < end {
        // SAFETY: p < end.
        let OffsetPair {
            q_off: query_offset,
            s_off: subject_offset,
        } = unsafe { p.read() };
        // Map the hit diagonal (`query_offset` minus `subject_offset`) into the unit table.
        let cell = cells.cell(query_offset, subject_offset);
        debug_assert!(cell < width, "unit diagonal outside its table");
        // SAFETY: cell < width (the caller's bound; a masked cell is at most the mask, width - 1).
        let entry = unsafe { diag_ptr.add(cell) };
        // SAFETY: as above.
        let raw = unsafe { (*entry).raw_bits() };
        // s - L and diff - wordsize for a flag-0 cell (module doc).
        let d = subject_offset.wrapping_sub(raw) as i32;
        let candidate = (d as u32).wrapping_add(k) < k;
        // Return to the caller (`rare`) on flagged cells or hits passing both distance tests.
        if ((raw as i32) < 0) | candidate {
            return p;
        }
        // Update `last_hit` when outside the window, or keep the existing entry on an overlapping hit.
        let next = if d >= 0 {
            subject_offset.wrapping_add(window_u)
        } else {
            raw
        };
        // SAFETY: as above.
        unsafe { (*entry).set_raw_bits(next) };
        // SAFETY: p < end, so p + 1 <= end.
        p = unsafe { p.add(1) };
    }
    end
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-606
// A short unit always has subject offset s with s + window < 32768. A normal
// cell stores L = last_hit exactly. A marked cell stores bit 15 and the first
// s that clears the flag, L - window, clamped to the observable range. NCBI
// compares a flagged L as unsigned. A negative L therefore never clears.
//
// For a normal cell, wordsize <= s + window - L < window is equivalent to
// (L - s - 1) mod 2^32 < window - wordsize. For a marked cell, bit 15 alone
// puts the result above that range. In either case s >= the low 15 bits
// stores s + window with no flag. Otherwise a non-candidate keeps its cell.
const SHORT_FLAG: u16 = 1 << 15;

#[inline(always)]
fn short_state(entry: DiagStruct, window: u32) -> u16 {
    let last = entry.last_hit() as u32;
    if entry.flag() == 0 {
        debug_assert!(last < u32::from(SHORT_FLAG));
        last as u16
    } else {
        SHORT_FLAG | last.saturating_sub(window).min(u32::from(SHORT_FLAG - 1)) as u16
    }
}

// Keep the extension out of the chain loop. Its starting cell is always a
// normal candidate. The ordinary per-hit body does the context check, extension,
// tracking of batch boundaries and HSP emission in the original order.
#[inline(never)]
fn extend_short<S: XInitSink, M: TbxScore, const SENT: usize>(
    previous: u16,
    q: u32,
    s: u32,
    h: &XHitCtx<'_, M>,
    sink: &mut S,
) -> u16 {
    let mut entry = DiagStruct::default();
    entry.set_raw_bits(u32::from(previous));
    x_hit::<S, XNoProbe, M, SENT>(&mut entry, q, s, h, sink, &mut XNoProbe);
    short_state(entry, h.window as u32)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:337-360
// The exact group chains in a contiguous array of offsets relative to q_min.
// A three-residue key takes 15 bits. Its directory word gives a 20-bit start
// and a 12-bit count. The 16-bit offsets bound the span, not the concatenated
// coordinate or subject count. Groups outside these bounds keep the original
// scan, as do units that need diagnostic events, sliced tables or prefetch.
const START_BITS: u32 = 20;
const START_MASK: u32 = (1 << START_BITS) - 1;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
#[path = "x_tbx_word_start.rs"]
mod word_start;

pub(super) struct ShortChains {
    // Only one list of occurrences is allocated. When prepared, each
    // record contains the offset as well as the two selectors.
    starts: Option<word_start::Starts>,
    directory: Vec<u32>,
    offsets: Vec<u16>,
    // Inclusive upper bound of all relative offsets, checked during packing.
    span: usize,
}

impl ShortChains {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:337-360
    fn build<M: TbxScore>(group: &XGroup, h: Option<&XHitCtx<'_, M>>) -> Option<Self> {
        let lookup = &group.lookup;
        if lookup.word_length != 3
            || lookup.charsize != 5
            || lookup.alphabet_size
                != crate::algorithm::tblastx::lookup::LOOKUP_ALPHABET_SIZE as i32
            || x_unit_span(group) > usize::from(u16::MAX)
            || lookup.longest_chain <= 0
            || lookup.longest_chain as u32 > u32::MAX >> START_BITS
        {
            return None;
        }
        // Count cells in either layout (rank-compacted or full). Allocate
        // exactly the required offsets, and never partially pack a group.
        let mut count = 0usize;
        for cell in lookup.backbone.iter() {
            count = count.checked_add(usize::try_from(cell.num_used).ok()?)?;
            if count > START_MASK as usize {
                return None;
            }
        }
        let mut directory = vec![0u32; 1 << 15];
        let mut starts = h.and_then(|h| word_start::Starts::new(group, h, count));
        let mut offsets = Vec::with_capacity(if starts.is_some() { 0 } else { count });
        let mut written = 0usize;
        // Only the set bits name nonempty chains. The generic accessor
        // handles both inline and overflow storage and both table layouts.
        for (i, &bits) in lookup.pv.iter().enumerate() {
            let mut pending = bits;
            while pending != 0 {
                let key = 32 * i + pending.trailing_zeros() as usize;
                pending &= pending - 1;
                let hits = group.hits(key);
                directory[key] = (hits.len() as u32) << START_BITS | written as u32;
                for &q in hits {
                    let relative = (q as u32).checked_sub(group.q_min)?;
                    if q as u32 > group.q_max {
                        return None;
                    }
                    if let (Some(records), Some(h)) = (&mut starts, h) {
                        records.push(h, key, q as u32, relative as u16)?;
                    } else {
                        offsets.push(relative as u16);
                    }
                    written += 1;
                }
            }
        }
        (count == written).then_some(Self {
            starts,
            directory,
            offsets,
            span: x_unit_span(group),
        })
    }

    #[inline(always)]
    fn hits(&self, key: usize) -> &[u16] {
        let run = self.directory[key];
        let first = (run & START_MASK) as usize;
        let len = (run >> START_BITS) as usize;
        &self.offsets[first..first + len]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-606
// A cell for q at subject offset s is q - q_min + (subject_len - 1 - s).
// Only candidates need their absolute q for context lookup and extension.
#[inline(always)]
fn short_hit<S: XInitSink, M: TbxScore, const SENT: usize>(
    cell: &mut u16,
    q: u32,
    s: u32,
    h: &XHitCtx<'_, M>,
    sink: &mut S,
) {
    let old = *cell;
    let window = h.window as u32;
    *cell = if u32::from(old).wrapping_sub(s + 1) < window - 3 {
        extend_short::<S, M, SENT>(old, q, s, h, sink)
    } else if s >= u32::from(old & (SHORT_FLAG - 1)) {
        (s + window) as u16
    } else {
        old
    };
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
// Update only expired or reset cells. A candidate has s < old <= s + window - 3
// and no flag, so keeps its original value until the extension. All other
// outcomes are idempotent at the same s: a reset gives s + window, an overlap.
#[inline(always)]
fn flat_step(cell: &mut u16, s: u32, window: u32) -> bool {
    let old = *cell;
    *cell = if s >= u32::from(old & (SHORT_FLAG - 1)) {
        (s + window) as u16
    } else {
        old
    };
    u32::from(old).wrapping_sub(s + 1) < window - 3
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
// Two consecutive hits of one subject word share a single extension branch.
// If either needs the ordinary per-hit body, replay both in their original
// order. Non-candidate updates are idempotent, and candidate cells have not
// changed. Even when the two offsets coincide, the first pass leaves either
// the same candidate twice or an expired/overlapping/masked cell twice.
// The second hit then sees the exact outcome of the first extension.
//
// SAFETY: every offset is strictly below diag.len(). The callback updates
// just that diagonal, with the ordinary short_hit transition.
#[inline(always)]
unsafe fn flat_word(
    offsets: &[u16],
    diag: &mut [u16],
    s: u32,
    window: u32,
    mut resolve: impl FnMut(&mut u16, u16),
) {
    let (pairs, tail) = offsets.as_chunks::<2>();
    for &[a, b] in pairs {
        // SAFETY: both offsets are in the caller's range. Each mutable
        // borrow ends before the next, including when a == b.
        let first = flat_step(unsafe { diag.get_unchecked_mut(usize::from(a)) }, s, window);
        let second = flat_step(unsafe { diag.get_unchecked_mut(usize::from(b)) }, s, window);
        if first | second {
            resolve(&mut diag[usize::from(a)], a);
            resolve(&mut diag[usize::from(b)], b);
        }
    }
    if let Some(&last) = tail.first() {
        resolve(&mut diag[usize::from(last)], last);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
#[inline(never)]
fn scan_flat<S: XInitSink, M: TbxScore, const SENT: usize>(
    chains: &ShortChains,
    q_min: u32,
    h: &XHitCtx<'_, M>,
    diag: &mut [u16],
    sink: &mut S,
) {
    assert!(diag.len() >= chains.span + h.subject.len());
    for (s, word) in h.subject.windows(3).enumerate() {
        let key = (usize::from(word[0]) << 10) | (usize::from(word[1]) << 5) | usize::from(word[2]);
        let shift = h.subject.len() - 1 - s;
        let s = s as u32;
        // SAFETY: build checks each relative offset against span. The
        // assertion above leaves at least span + 1 cells after this shift.
        unsafe {
            flat_word(
                chains.hits(key),
                &mut diag[shift..],
                s,
                h.window as u32,
                |cell, offset| {
                    short_hit::<S, M, SENT>(cell, q_min + u32::from(offset), s, h, sink);
                },
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
// One unmasked chunk has one complete scan range. The ordinary scanner emits
// each word's query positions in chain order, pausing only between words when
// the pairs buffer fills. Consume the same chains directly. A unit's two-hit
// state persists across those boundaries and the lookup is immutable.
#[inline(never)]
fn short_chains<S: XInitSink, M: TbxScore, const SENT: usize>(
    group: &XGroup,
    h: &XHitCtx<'_, M>,
    diag: &mut [u16],
    sink: &mut S,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158
    // A group's first user makes one immutable list, never a second
    // copy for later units. Mixed batches may also have a chunk without
    // sentinels: that chunk can always read the original group below.
    let prepare = SENT == 3 && M::BLOSUM62;
    let build = || ShortChains::build(group, prepare.then_some(h));
    if let Some(chains) = group.short.get_or_init(build) {
        if let Some(starts) = &chains.starts {
            if prepare {
                return starts.scan(chains, group.q_min, h, diag, sink);
            }
        } else {
            return scan_flat::<S, M, SENT>(chains, group.q_min, h, diag, sink);
        }
    }
    let lo = group.q_min.wrapping_sub(h.subject.len() as u32 - 1);
    for (s, word) in h.subject.windows(3).enumerate() {
        // The table packs three NCBIstdaa letters into three five-bit fields.
        let index =
            (usize::from(word[0]) << 10) | (usize::from(word[1]) << 5) | usize::from(word[2]);
        let s = s as u32;
        let base = lo.wrapping_add(s);
        for &q in group.hits(index) {
            let q = q as u32;
            let cell = &mut diag[q.wrapping_sub(base) as usize];
            short_hit::<S, M, SENT>(cell, q, s, h, sink);
        }
    }
}

impl<M: TbxScore> XPairPar<M> {
    // The width condition is a representation bound, independent of hits,
    // scores or query count. Sliced scans and delayed extensions have separate
    // dispatchers. Masked unit tables retain their own addressing rule.
    fn stream_short<S: XInitSink>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        sink: &mut S,
    ) -> bool {
        let chunk = unit.chunk;
        let group = &self.groups[unit.g];
        if inp.wordsize != 3
            || inp.window <= 3
            || chunk.length < 3
            || chunk.length.saturating_add(inp.window as usize) >= usize::from(SHORT_FLAG)
            || group.lookup.word_length != 3
            || group.lookup.charsize != 5
            || self.x_unit_mask(unit, inp.window).is_some()
        {
            return false;
        }
        let frame = &inp.s_frames_preliminary[unit.f];
        let full = &frame.aa_seq;
        let from = 1 + chunk.offset;
        let sent = self.x_unit_sent(unit, inp);
        let h = XHitCtx {
            diag_offset: inp.window,
            window: inp.window,
            wordsize: inp.wordsize,
            lookup: &group.lookup,
            ctx_of: &self.ctx_of,
            contexts: inp.contexts,
            cutoff_scores: inp.cutoff_scores,
            x_dropoff_per_context: inp.x_dropoff_per_context,
            subject: &full[from..from + chunk.length],
            subject_sent: if sent { full } else { &[] },
            s_f_idx: unit.f,
            s_frame: frame.frame,
            s_idx: inp.s_idx,
            s_len: inp.s_len,
            sc: self.sc,
            query_batch: inp.query_batch(),
        };
        let diag = &mut scratch.short_diag;
        diag.clear();
        diag.resize(x_unit_width(group, &chunk), 0);
        if sent {
            assert!(M::BLOSUM62 || self.sc.word() == 3);
            short_chains::<S, M, 3>(group, &h, diag, sink);
        } else {
            short_chains::<S, M, 0>(group, &h, diag, sink);
        }
        true
    }
}

impl<M: TbxScore> XPairPar<M> {
    // EXPERIMENT (LOSAT_X_TBXHITBF): dispatch of the units without probes (`run_unit`,
    // `run_unit_compact`) by the switch and `fits`; LOSAT_X_TBXHITSTEP: by `steps_on`, between the
    // instances of `scan_unit_bf` (`STEP`), so that each keeps the loop of its form in its
    // registers.
    /// `scan_unit` without probes, or its branch-free hit loop.
    #[inline(always)]
    pub(super) fn scan_unit_or_bf<S: XInitSink, const PF: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if unit_bf(on(), unit.chunk.length, inp.window, inp.wordsize) {
            if steps_on() {
                if !PF && self.stream_short(unit, inp, scratch, init_hsps) {
                    return;
                }
                self.scan_unit_bf_of::<S, PF, true>(unit, inp, scratch, init_hsps);
            } else {
                self.scan_unit_bf_of::<S, PF, false>(unit, inp, scratch, init_hsps);
            }
        } else {
            self.scan_unit::<S, XNoProbe, PF>(unit, inp, scratch, init_hsps, &mut XNoProbe);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXUNGAPSENT): the branch-free loop's units by `x_unit_sent`, between the
    // instances of `scan_unit_bf` (`SENT`: the search's word length, the walks
    // `TbxScore::sent_two_hit_of` of 2 or 3 letters, or 0), so that the instance without the switch
    // keeps the code it had before it.
    /// `scan_unit_bf` with the hit loop `STEP` (LOSAT_X_TBXHITSTEP) and the walks of the unit.
    #[inline(always)]
    fn scan_unit_bf_of<S: XInitSink, const PF: bool, const STEP: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if self.x_unit_sent(unit, inp) {
            // The walks of the search's word length (`XPairPar::sent`: 2 or 3 letters); 2
            // only in another instance than BLOSUM62's (whose words have 3).
            if !M::BLOSUM62 && self.sc.word() == 2 {
                self.scan_unit_bf::<S, PF, STEP, 2>(unit, inp, scratch, init_hsps);
            } else {
                assert!(M::BLOSUM62 || self.sc.word() == 3);
                self.scan_unit_bf::<S, PF, STEP, 3>(unit, inp, scratch, init_hsps);
            }
        } else {
            self.scan_unit_bf::<S, PF, STEP, 0>(unit, inp, scratch, init_hsps);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF): its own function, so that the loop gets its own registers; the
    // units outside the switch run the instance of `scan_unit` without it.
    /// `scan_unit` with the branch-free hit loop (`STEP`: LOSAT_X_TBXHITSTEP's form).
    #[inline(never)]
    fn scan_unit_bf<S: XInitSink, const PF: bool, const STEP: bool, const SENT: usize>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        self.scan_unit_hits::<S, XNoProbe, PF, true, STEP, SENT>(
            unit,
            inp,
            scratch,
            init_hsps,
            &mut XNoProbe,
        );
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF): dispatch of the batched scan (LOSAT_X_TBXEXTBATCH) by the
    // switch and `fits`; LOSAT_X_TBXHITSTEP: by `steps_on`, as `scan_unit_or_bf`.
    /// `scan_unit_batched` with full batches, or its branch-free hit loop.
    #[inline(always)]
    pub(super) fn scan_unit_batched_or_bf<S: XInitSink, const PF: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if unit_bf(on(), unit.chunk.length, inp.window, inp.wordsize) {
            if steps_on() {
                self.scan_unit_batched_bf_of::<S, PF, true>(unit, inp, scratch, init_hsps);
            } else {
                self.scan_unit_batched_bf_of::<S, PF, false>(unit, inp, scratch, init_hsps);
            }
        } else {
            self.scan_unit_batched::<S, PF>(unit, inp, scratch, init_hsps, x_tbx_extbatch::BATCH);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXUNGAPSENT): by `x_unit_sent`, as `scan_unit_bf_of`.
    /// `scan_unit_batched_bf` with the hit loop `STEP` and the walks of the unit.
    #[inline(always)]
    fn scan_unit_batched_bf_of<S: XInitSink, const PF: bool, const STEP: bool>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if self.x_unit_sent(unit, inp) {
            // The walks of the search's word length (`XPairPar::sent`: 2 or 3 letters); 2
            // only in another instance than BLOSUM62's (whose words have 3).
            if !M::BLOSUM62 && self.sc.word() == 2 {
                self.scan_unit_batched_bf::<S, PF, STEP, 2>(unit, inp, scratch, init_hsps);
            } else {
                assert!(M::BLOSUM62 || self.sc.word() == 3);
                self.scan_unit_batched_bf::<S, PF, STEP, 3>(unit, inp, scratch, init_hsps);
            }
        } else {
            self.scan_unit_batched_bf::<S, PF, STEP, 0>(unit, inp, scratch, init_hsps);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF): its own function, as `scan_unit_bf`.
    /// `scan_unit_batched` with full batches and the branch-free hit loop (`STEP` as there).
    #[inline(never)]
    fn scan_unit_batched_bf<S: XInitSink, const PF: bool, const STEP: bool, const SENT: usize>(
        &self,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        self.scan_unit_batched_hits::<S, PF, true, STEP, SENT>(
            unit,
            inp,
            scratch,
            init_hsps,
            x_tbx_extbatch::BATCH,
        );
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF): dispatch of the scan in slices (LOSAT_X_TBXQSLICE) by the
    // switch and `fits`; LOSAT_X_TBXHITSTEP: by `steps_on`, as `scan_unit_or_bf`.
    /// `scan_unit_sliced` (batched extensions with `B`, the prefetch with `PF`), or its
    /// branch-free hit loop.
    #[inline(always)]
    pub(super) fn scan_unit_sliced_or_bf<S: XInitSink, const B: bool, const PF: bool>(
        &self,
        group: &XSliced,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if unit_bf(on(), unit.chunk.length, inp.window, inp.wordsize) {
            if steps_on() {
                self.scan_unit_sliced_bf_of::<S, B, PF, true>(group, unit, inp, scratch, init_hsps);
            } else {
                self.scan_unit_sliced_bf_of::<S, B, PF, false>(
                    group, unit, inp, scratch, init_hsps,
                );
            }
        } else {
            self.scan_unit_sliced::<S, B, PF>(group, unit, inp, scratch, init_hsps);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXUNGAPSENT): by `x_unit_sent`, as `scan_unit_bf_of`.
    /// `scan_unit_sliced_bf` with the hit loop `STEP` and the walks of the unit.
    #[inline(always)]
    fn scan_unit_sliced_bf_of<S: XInitSink, const B: bool, const PF: bool, const STEP: bool>(
        &self,
        group: &XSliced,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        if self.x_unit_sent(unit, inp) {
            // The walks of the search's word length (`XPairPar::sent`: 2 or 3 letters); 2
            // only in another instance than BLOSUM62's (whose words have 3).
            if !M::BLOSUM62 && self.sc.word() == 2 {
                self.scan_unit_sliced_bf::<S, B, PF, STEP, 2>(group, unit, inp, scratch, init_hsps);
            } else {
                assert!(M::BLOSUM62 || self.sc.word() == 3);
                self.scan_unit_sliced_bf::<S, B, PF, STEP, 3>(group, unit, inp, scratch, init_hsps);
            }
        } else {
            self.scan_unit_sliced_bf::<S, B, PF, STEP, 0>(group, unit, inp, scratch, init_hsps);
        }
    }

    // EXPERIMENT (LOSAT_X_TBXHITBF): its own function, as `scan_unit_bf`.
    /// `scan_unit_sliced` with the branch-free hit loop (`STEP` as in `scan_unit_bf`).
    #[inline(never)]
    fn scan_unit_sliced_bf<
        S: XInitSink,
        const B: bool,
        const PF: bool,
        const STEP: bool,
        const SENT: usize,
    >(
        &self,
        group: &XSliced,
        unit: &XUnit,
        inp: &XSubject<'_>,
        scratch: &mut XScratch,
        init_hsps: &mut S,
    ) {
        self.scan_unit_sliced_hits::<S, B, PF, true, STEP, SENT>(
            group, unit, inp, scratch, init_hsps,
        );
    }
}

#[cfg(test)]
#[path = "x_tbx_hitbf_tests.rs"]
mod tests;
