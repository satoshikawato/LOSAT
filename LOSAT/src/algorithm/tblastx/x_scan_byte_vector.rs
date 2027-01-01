//! The vector forms of the scan on presence bytes (`x_scan_byte.rs`, whose module text describes
//! them): the candidate stage with its list by masks (LOSAT_X_LISTSTEP), the copy stage with its
//! chain runs (LOSAT_X_CHAINRUN), and the copy on held pointers (LOSAT_X_COPYHOLD). One code for
//! x86-64 (AVX2 and POPCNT), little-endian aarch64 (NEON) and wasm32 (simd128) over the lane
//! operations of `x_scan_byte_lanes.rs`. `vector_detected` says whether the CPU has them.

use super::*;
use lanes::*;

#[path = "x_scan_byte_lanes.rs"]
mod lanes;

// No NCBI counterpart: what the vector forms need of a list entry; the candidates and their order
// are NCBI's.
/// The vector forms of a list entry (`XCand`): its lanes in the list by masks, and its copy stage.
pub(super) trait VectorCand: Copy {
    /// The list by masks: the first position (or subject offset) of a step, in every lane.
    type Lanes: Copy;
    /// The list by masks: the lanes of the first step of the block that starts at `block_first`
    /// (the entry of its first word).
    ///
    /// # Safety
    /// The CPU has the vector forms.
    unsafe fn lanes(block_first: usize) -> Self::Lanes;
    /// The list by masks: the lanes of the next step (`X_LIST_STEP` words on).
    ///
    /// # Safety
    /// The CPU has the vector forms.
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes;
    /// The list by masks: writes at `out` the eight entries `lanes + at[j]`.
    ///
    /// # Safety
    /// `out` has eight entries to write; `at` is a row of `X_MASK_POS`; the CPU has the vector forms.
    unsafe fn put_lanes(out: *mut Self, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]);
    /// The vector copy stage of this entry: `copy_vector` (`copy_vector_run` when `RUN`) for `u16`,
    /// `copy_hold` (`copy_hold_run`) for `XOff`.
    ///
    /// # Safety
    /// As `copy_block`; the CPU has the vector forms.
    #[allow(clippy::too_many_arguments)]
    unsafe fn copy_of<const RUN: bool>(
        table: &Table,
        dest: *mut BlastOffsetPair,
        index: &[MaybeUninit<u16>; X_BLOCK],
        cand: &[MaybeUninit<Self>; X_BLOCK],
        n: usize,
        first: usize,
        block_first: usize,
        totalhits: i32,
        array_size: i32,
    ) -> (i32, Option<u32>);
}

impl VectorCand for u16 {
    type Lanes = Lanes16;
    #[inline(always)]
    unsafe fn lanes(_block_first: usize) -> Self::Lanes {
        lanes16()
    }
    #[inline(always)]
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes {
        lanes16_on(lanes)
    }
    #[inline(always)]
    unsafe fn put_lanes(out: *mut u16, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]) {
        put_lanes16(out, lanes, at)
    }
    #[inline(always)]
    unsafe fn copy_of<const RUN: bool>(
        table: &Table,
        dest: *mut BlastOffsetPair,
        index: &[MaybeUninit<u16>; X_BLOCK],
        cand: &[MaybeUninit<u16>; X_BLOCK],
        n: usize,
        first: usize,
        block_first: usize,
        totalhits: i32,
        array_size: i32,
    ) -> (i32, Option<u32>) {
        if RUN {
            return copy_vector_run(
                table,
                dest,
                index,
                cand,
                n,
                first,
                block_first,
                totalhits,
                array_size,
            );
        }
        copy_vector(
            table,
            dest,
            index,
            cand,
            n,
            first,
            block_first,
            totalhits,
            array_size,
        )
    }
}

impl VectorCand for XOff {
    type Lanes = Lanes32;
    #[inline(always)]
    unsafe fn lanes(block_first: usize) -> Self::Lanes {
        lanes32(block_first as u32)
    }
    #[inline(always)]
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes {
        lanes32_on(lanes)
    }
    #[inline(always)]
    unsafe fn put_lanes(out: *mut XOff, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]) {
        put_lanes32(out.cast::<u32>(), lanes, at)
    }
    #[inline(always)]
    unsafe fn copy_of<const RUN: bool>(
        table: &Table,
        dest: *mut BlastOffsetPair,
        index: &[MaybeUninit<u16>; X_BLOCK],
        cand: &[MaybeUninit<XOff>; X_BLOCK],
        n: usize,
        first: usize,
        block_first: usize,
        totalhits: i32,
        array_size: i32,
    ) -> (i32, Option<u32>) {
        // SAFETY: `XOff` is `repr(transparent)` over `u32`: the same list, read as `u32`.
        let cand =
            &*(cand as *const [MaybeUninit<XOff>; X_BLOCK]).cast::<[MaybeUninit<u32>; X_BLOCK]>();
        let form = probe() & 3;
        if form != 0 {
            let f = match form {
                1 => copy_two_full::<1>,
                2 => copy_two_full::<2>,
                _ => copy_two_full::<3>,
            };
            return f(
                table,
                dest,
                index,
                cand,
                n,
                first,
                block_first,
                totalhits,
                array_size,
            );
        }
        if RUN {
            return copy_hold_run(
                table,
                dest,
                index,
                cand,
                n,
                first,
                block_first,
                totalhits,
                array_size,
            );
        }
        copy_hold(
            table,
            dest,
            index,
            cand,
            n,
            first,
            block_first,
            totalhits,
            array_size,
        )
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107,121-127,55-57
// (cited at `candidates`)
/// The vector candidate stage: `candidates` with the indexes made 16 at a time (`put_indexes`),
/// listed by masks when `MASK` (`list_mask`, LOSAT_X_LISTSTEP), else by `list`; the same values.
/// One function per list form (`candidates_any` chooses once per block), so neither form's loop
/// holds the other's code. `T` is the list entry of the block that starts at `block_first`
/// (`XCand`; LOSAT_X_COPYHOLD).
///
/// # Safety
/// The CPU has the vector forms (`vector_detected`), and every byte of `presence` is 0 or 1 (as
/// `list`).
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,popcnt"))]
#[inline(never)]
pub(super) unsafe fn candidates_vector<T: XCand, const MASK: bool>(
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    let words = letters.len() - 2;
    let l = letters.as_ptr();
    let ixp = index.as_mut_ptr().cast::<u16>();
    let mask = index_mask();
    let mut k = 0usize;
    // Words k .. k + 16 read the letters k .. k + 18 (the last load ends at k + 18).
    while k + 16 <= words {
        put_indexes(ixp.add(k), l.add(k), mask);
        k += 16;
    }
    while k < words {
        let v = (*l.add(k) as u16) << 10 | (*l.add(k + 1) as u16) << 5 | *l.add(k + 2) as u16;
        *ixp.add(k) = v & X_MASK as u16;
        k += 1;
    }
    // SAFETY: the indexes of the block's `words` words were written above, each masked with
    // `X_MASK` (the vector loop's `mask`, the tail's `&`); every presence byte is 0 or 1, and the
    // CPU has the vector forms (caller).
    let index = written(&index[..words]);
    if MASK {
        return list_mask(index, presence, cand, block_first);
    }
    list(index, presence, cand, block_first)
}

// No NCBI counterpart: the size of a step's candidate list.
/// The bits set in `mask`, a step's mask, for `x_list_neon` of `lookup::x_clut_scan`.
///
/// # Safety
/// `mask` is below 256.
#[cfg(target_arch = "aarch64")]
#[inline(always)]
pub(crate) unsafe fn step_bits(mask: usize) -> usize {
    bits_set(mask)
}

// No NCBI counterpart: how many words `list_mask` takes at a time; NCBI tests one word at a time.
/// EXPERIMENT (LOSAT_X_LISTSTEP): the words a step of `list_mask` (the bits of a step's mask, the
/// bytes of a row of `X_MASK_POS`; the block lister of `lookup::x_clut_scan` asserts it is 8).
pub(crate) const X_LIST_STEP: usize = 8;

// No NCBI counterpart: a code-generation hint (no instruction); it changes no value.
/// `entry`, with how it was computed hidden from the compiler (an empty `asm!`), so that the add
/// that made it stays an add and is not folded into the next store's address (module text). On
/// wasm32, for which stable Rust has no `asm!`, `entry` as it is.
#[inline(always)]
// The block reads and writes no memory: the pointer only passes through a register (`nomem` holds).
#[allow(clippy::pointers_in_nomem_asm_block)]
#[cfg_attr(target_arch = "wasm32", allow(unused_mut))]
fn opaque_entry<P>(mut entry: *mut P) -> *mut P {
    // SAFETY: no instruction (an assembler comment that names the register): the register keeps
    // the pointer; no memory, stack or flags are touched.
    #[cfg(not(target_arch = "wasm32"))]
    unsafe {
        std::arch::asm!(
            "/* {entry} */",
            entry = inout(reg) entry,
            options(pure, nomem, nostack, preserves_flags),
        );
    }
    entry
}

// No NCBI counterpart: a code-generation hint (no instruction); it changes no value.
/// `bits`, with how it was computed hidden from the compiler (an empty `asm!`, as
/// `opaque_entry`), so that `list_mask`'s mask is made as two sums of four bytes (on x86-64
/// three `lea` each) and one shift and add, not regrouped into eight shifted terms. On wasm32
/// `bits` as it is.
#[inline(always)]
#[cfg_attr(target_arch = "wasm32", allow(unused_mut))]
fn opaque_bits(mut bits: usize) -> usize {
    // SAFETY: no instruction (an assembler comment that names the register); no memory, stack or
    // flags are touched.
    #[cfg(not(target_arch = "wasm32"))]
    unsafe {
        std::arch::asm!(
            "/* {bits} */",
            bits = inout(reg) bits,
            options(pure, nomem, nostack, preserves_flags),
        );
    }
    bits
}

// No NCBI counterpart: a table of bit positions; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_LISTSTEP, LOSAT_X_CLUTBLOCK): for each mask of a step's presence bytes
/// (bit `j` = word `j` of the step), the positions of its set bits in ascending order, then zeros
/// (`list_mask`; the block lister of the compressed tables, `lookup::x_clut_scan`); 2 KiB, on
/// cache-line boundaries.
#[repr(C, align(64))]
pub(crate) struct MaskPositions(pub(crate) [[u8; X_LIST_STEP]; 1 << X_LIST_STEP]);

/// EXPERIMENT (LOSAT_X_LISTSTEP, LOSAT_X_CLUTBLOCK): `MaskPositions`, made when the crate is
/// compiled.
pub(crate) static X_MASK_POS: MaskPositions = MaskPositions(mask_positions());

// No NCBI counterpart: builds `X_MASK_POS` when the crate is compiled.
/// The positions of the set bits of each eight-bit mask, ascending, then zeros.
const fn mask_positions() -> [[u8; X_LIST_STEP]; 1 << X_LIST_STEP] {
    let mut table = [[0u8; X_LIST_STEP]; 1 << X_LIST_STEP];
    let mut mask = 0;
    while mask < 1 << X_LIST_STEP {
        let mut set = 0;
        let mut j = 0;
        while j < X_LIST_STEP {
            if (mask >> j) & 1 == 1 {
                table[mask][set] = j as u8;
                set += 1;
            }
            j += 1;
        }
        mask += 1;
    }
    table
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83,90 (cited at `list`)
/// EXPERIMENT (LOSAT_X_LISTSTEP): `list` with `X_LIST_STEP` words a step and no store or pointer
/// move per word (module text): the step's presence bytes read first and summed into the step's
/// mask (bit `j` = word `j`), the positions of its set bits read from `X_MASK_POS`, the eight
/// entries `k + X_MASK_POS[mask][j]` of the step of word `k` written at once at the entry
/// pointer (`put_lanes`), and the pointer moved on by the count of the mask's set bits through
/// `opaque_entry`; the words after the last whole step one by one, as `list`. The same candidates
/// in the same order: a step's entries past its set bits are written too, but the next step (or
/// word) writes from the first of them, and those the last write leaves lie at and after the count
/// returned, which bounds every read of `cand` (`cand[..n]`). The entries are the list's `T`
/// (`XCand`: the step's lanes and store; as `XOff`s the words' subject offsets in the block that
/// starts at `block_first`).
///
/// # Safety
/// As `list`: every index of `index` is at most `X_MASK` and every byte of `presence` is 0 or 1.
/// The CPU has the vector forms.
#[inline(always)]
unsafe fn list_mask<T: XCand>(
    index: &[u16],
    presence: &[u8; X_MASK + 1],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    const _: () = assert!(X_LIST_STEP == 8 && X_BLOCK <= u16::MAX as usize);
    let start = cand.as_mut_ptr().cast::<T>();
    let mut out = start;
    let p = presence.as_ptr();
    let at = X_MASK_POS.0.as_ptr();
    let (steps, rest) = index.as_chunks::<X_LIST_STEP>();
    // The entry of the step's first word in every lane: word 0's, then `X_LIST_STEP` more a step.
    let mut lanes = T::lanes(block_first);
    for w in steps {
        debug_assert!(w.iter().all(|&ix| ix as usize <= X_MASK));
        // SAFETY: (caller) every index is at most `X_MASK`, the last index of `presence` (its type
        // has `X_MASK + 1` bytes); every presence byte is 0 or 1, so the mask is below 256 (a row
        // of `X_MASK_POS`) and `out` is `start + n` with `n` at most the words before the step: the
        // step's eight entries end at most at its last word, at most `index.len() <= X_BLOCK`,
        // inside `cand`. The CPU has the vector forms (caller).
        unsafe {
            debug_assert!(
                out.offset_from_unsigned(start) <= w.as_ptr().offset_from_unsigned(index.as_ptr())
            );
            let b = w.map(|ix| *p.add(ix as usize) as usize);
            let low = b[0] + 2 * b[1] + 4 * b[2] + 8 * b[3];
            let high = opaque_bits(b[4] + 2 * b[5] + 4 * b[6] + 8 * b[7]);
            let mask = low + 16 * high;
            debug_assert!(mask < 1 << X_LIST_STEP);
            T::put_lanes(out, lanes, at.add(mask));
            out = opaque_entry(out.add(bits_set(mask)));
            lanes = T::lanes_on(lanes);
        }
    }
    let mut k = steps.len() * X_LIST_STEP;
    for &ix in rest {
        debug_assert!(ix as usize <= X_MASK);
        // SAFETY: as `list`: `out` is `start + n` with `n` at most the words before word `k`.
        unsafe {
            let bit = *p.add(ix as usize) as usize;
            out.write(T::of(k, block_first));
            out = out.add(bit);
        }
        k += 1;
    }
    // SAFETY: `out` was moved on from `start` inside `cand`, never back.
    unsafe { out.offset_from_unsigned(start) }
}

/// The vector copy stage (`copy_block` with the vector writes).
///
/// # Safety
/// As `copy`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_vector(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u16>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block::<u16, true, false>(
        table,
        dest,
        index,
        cand,
        n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

/// The vector copy stage with the chain runs (`copy_block` with the runs of `write_chain_vector`,
/// LOSAT_X_CHAINRUN).
///
/// # Safety
/// As `copy`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_vector_run(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u16>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block::<u16, true, true>(
        table,
        dest,
        index,
        cand,
        n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

/// EXPERIMENT (LOSAT_X_COPYHOLD): the vector copy stage of a list of subject offsets that holds its
/// pointers through the block (`copy_block_hold`).
///
/// # Safety
/// As `copy`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_hold(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u32>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block_hold::<false>(
        table,
        dest,
        index,
        cand,
        n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

/// EXPERIMENT (LOSAT_X_COPYHOLD): `copy_hold` with the chain runs (LOSAT_X_CHAINRUN).
///
/// # Safety
/// As `copy`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_hold_run(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u32>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block_hold::<true>(
        table,
        dest,
        index,
        cand,
        n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

// No NCBI counterpart: a view of LOSAT's scratch (`XScanHeldOf`); it computes nothing.
/// The index array of a block moved back by the block's first subject offset `block_first`:
/// `at_s.wrapping_add(s)` is the index of the word at subject offset `s` (the same array), hidden
/// from the compiler (`opaque_entry`) so that the move stays out of the copy's loops.
#[inline(always)]
fn at_s(index: &[MaybeUninit<u16>; X_BLOCK], block_first: usize) -> *const u16 {
    opaque_entry(
        index
            .as_ptr()
            .cast::<u16>()
            .wrapping_sub(block_first)
            .cast_mut(),
    )
    .cast_const()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:91-123 (cited at
// `copy_block`)
/// EXPERIMENT (LOSAT_X_COPYHOLD): `copy_block` with the vector writes for a list of subject offsets
/// (`cand[first..n]`, of the block that starts at `block_first`), in NCBI's order with the same
/// tests, total and stopping word, on pointers held through the whole block: `c` the next
/// candidate's entry, `end` the end of the list, `d` the next pair (`dest` plus the total) and
/// `lim` the end of the offset array (`dest + array_size`), `end` and `lim` set once. NCBI's test
/// of a cell (`numhits > array_size - totalhits`) is `numhits > lim - d`, and the room of
/// `room_for_rest` (`totalhits + AA_HITS_PER_CELL * (n - i) <= array_size`) is
/// `AA_HITS_PER_CELL * (end - c) <= lim - d`: the same values, since `d - dest` is the total and
/// `end - c` the candidates left (`n - i`). A cell of up to `AA_HITS_PER_CELL` hits reads its index
/// through `at_s` and writes its pairs by `write_cell_hold`, `d` moved on through `opaque_entry`; a
/// larger cell is tested and written on the same pointers, and the loop goes on from the next
/// candidate with no count made or read. The total is made from `d` only where the copy returns.
///
/// `d` never passes `lim` (so `lim - d` is never negative, and `d` stays in the offset array):
/// it starts at the total, at most `array_size`; a cell written under the room adds at most
/// `AA_HITS_PER_CELL` hits, and the room holds that many for every candidate left; any other cell
/// is written only after NCBI's test, so its hits fit before `lim`. The writes past a cell's hits
/// (a cell's four pairs, a chain's run) lie in the slack after `lim`, as in `copy_block`.
///
/// # Safety
/// As `copy_block` with `VECTOR`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_block_hold<const RUN: bool>(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u32>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    debug_assert!(first <= n && n <= X_BLOCK && 0 <= totalhits && totalhits <= array_size);
    let cand = cand.as_ptr().cast::<u32>();
    let at_s = at_s(index, block_first);
    let end = cand.add(n);
    let mut c = cand.add(first);
    let mut d = dest.add(totalhits as usize);
    let lim = dest.add(array_size as usize);
    while c != end {
        debug_assert!(d <= lim && c < end);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,100 (as
        // `room_for_rest`: `d <= lim`, above, so the difference is the room left).
        if AA_HITS_PER_CELL * end.offset_from_unsigned(c) <= lim.offset_from_unsigned(d) {
            // As `copy_block`: the cells of up to `AA_HITS_PER_CELL` hits, up to the next larger
            // cell (`c != end` here), which leaves the loop with its cell and hit count.
            let (cell, numhits) = loop {
                let cell = table.backbone.add(*at_s.wrapping_add(*c as usize) as usize);
                let numhits = (*cell).num_used;
                if numhits as usize > AA_HITS_PER_CELL {
                    break (cell, numhits);
                }
                write_cell_hold(d, cell, c);
                d = opaque_entry(d.add(numhits as usize));
                c = c.add(1);
                if c == end {
                    return (d.offset_from_unsigned(dest) as i32, None);
                }
            };
            let s_off = *c;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
            if numhits > lim.offset_from_unsigned(d) as i32 {
                return (d.offset_from_unsigned(dest) as i32, Some(s_off));
            }
            write_chain::<true, RUN>(table, d, cell, numhits as usize, s_off);
            d = opaque_entry(d.add(numhits as usize));
        } else {
            let s_off = *c;
            let cell = table
                .backbone
                .add(*at_s.wrapping_add(s_off as usize) as usize);
            let numhits = (*cell).num_used;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
            // (cited above)
            if numhits > lim.offset_from_unsigned(d) as i32 {
                return (d.offset_from_unsigned(dest) as i32, Some(s_off));
            }
            write::<true, RUN>(table, d, cell, numhits as usize, s_off);
            d = d.add(numhits as usize);
        }
        c = c.add(1);
    }
    (d.offset_from_unsigned(dest) as i32, None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114 (cited at
// `write_cell`)
/// EXPERIMENT (LOSAT_X_COPYHOLD): `write_cell_vector` with the subject offset read from its list
/// entry `at` into every lane (`offsets_at`), then the same store (`put_cell`).
///
/// # Safety
/// As `write_cell`; `at` points at the word's list entry; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[inline]
unsafe fn write_cell_hold(d: *mut BlastOffsetPair, cell: *const BackboneCell, at: *const u32) {
    put_cell(d, cell, offsets_at(at));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114 (cited at
// `write_cell`)
/// `write_cell` with four pairs written at once (`put_cell`).
///
/// # Safety
/// As `write_cell`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[inline]
pub(super) unsafe fn write_cell_vector(
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    s_off: u32,
) {
    put_cell(d, cell, offsets(s_off));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:103-105,110-114 (cited at
// `write_chain`)
/// `write_chain` with four pairs written at once (`put_four`). With `RUN` (LOSAT_X_CHAINRUN), a
/// chain that has `X_CHAIN_RUN` query offsets inside the overflow array from its start writes its
/// first `X_CHAIN_RUN` pairs without reading its hit count, and loops only past them.
///
/// # Safety
/// As `write_chain`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[inline]
pub(super) unsafe fn write_chain_vector<const RUN: bool>(
    table: &Table,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    let cursor = (*cell).cursor();
    let src = table.overflow.add(cursor);
    let high = chain_offsets(s_off);
    let mut j = 0;
    if RUN && cursor + X_CHAIN_RUN <= table.overflow_len {
        // A fixed count: the loop is unrolled and has no branch on `numhits`.
        while j < X_CHAIN_RUN {
            put_four(d.add(j), src.add(j), high);
            j += 4;
        }
        if numhits <= X_CHAIN_RUN {
            return;
        }
    }
    let whole = chain_whole(table, cursor, numhits);
    while j < whole {
        put_four(d.add(j), src.add(j), high);
        j += 4;
    }
    while j < numhits {
        *d.add(j) = BlastOffsetPair {
            q_off: *src.add(j) as u32,
            s_off,
        };
        j += 1;
    }
}

/// PROBE ARM-14 (SPDARM14): bits 0-1 the long step of the two-step copy (0 = the copy before), bit 2
/// the compacted tables' candidates from presence bytes, bit 3 the vector forms for tblastx's full
/// tables on aarch64.
pub(crate) fn probe() -> usize {
    static ON: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var("SPDARM14")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_two_full<const LONG: usize>(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u32>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    let backbone = table.backbone;
    copy_two::<LONG>(
        |ix| unsafe { backbone.add(ix) },
        table.overflow,
        dest,
        index,
        cand,
        n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

/// The two-step copy: every candidate's cell as four pairs (its entries, then its count), then the
/// runs of the cells with more hits than they hold, each written exactly (no pair past it).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_two<const LONG: usize>(
    cell_of: impl Fn(usize) -> *const BackboneCell,
    overflow: *const i32,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<u32>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    let mut long = [MaybeUninit::<*mut BlastOffsetPair>::uninit(); X_BLOCK];
    let long_first = long.as_mut_ptr().cast::<*mut BlastOffsetPair>();
    let mut l = long_first;
    let at_s = at_s(index, block_first);
    let cand = cand.as_ptr().cast::<u32>();
    let end = cand.add(n);
    let mut c = cand.add(first);
    let mut d = dest.add(totalhits as usize);
    let lim = dest.add(array_size as usize);
    let mut stop = None;
    // Forms 1 and 2: the cells of their own entries up to the block's first longer one, by the loop
    // of `copy_block_hold`; the rest of the block in two steps.
    if LONG != 3 && AA_HITS_PER_CELL * end.offset_from_unsigned(c) <= lim.offset_from_unsigned(d) {
        while c != end {
            let cell = cell_of(*at_s.wrapping_add(*c as usize) as usize);
            let numhits = (*cell).num_used as usize;
            if numhits > AA_HITS_PER_CELL {
                break;
            }
            write_cell_hold(d, cell, c);
            d = opaque_entry(d.add(numhits));
            c = c.add(1);
        }
        if c == end {
            return (d.offset_from_unsigned(dest) as i32, None);
        }
    }
    while c != end {
        let cell = cell_of(*at_s.wrapping_add(*c as usize) as usize);
        let numhits = (*cell).num_used as usize;
        let next = d.wrapping_add(numhits);
        if next > lim {
            stop = Some(*c);
            break;
        }
        write_cell_hold(d, cell, c);
        l.write(d);
        l = opaque_entry(l.add(usize::from(numhits > AA_HITS_PER_CELL)));
        d = opaque_entry(next);
        c = c.add(1);
    }
    let mut at = long_first.cast_const();
    while at != l.cast_const() {
        let d = *at;
        at = at.add(1);
        let s_off = (*d).s_off;
        let numhits = (*d.add(AA_HITS_PER_CELL)).q_off as usize;
        let cursor = BackboneCell::x_cursor_from((*d).q_off, (*d.add(1)).q_off);
        let src = overflow.add(cursor);
        let high = chain_offsets(s_off);
        put_four(d, src, high);
        let last = numhits - 4;
        // The fours written whatever the count: 8, 24 or 16 hits.
        let fixed = match LONG {
            2 | 4 => 8,
            _ => 16,
        };
        let mut i = 4;
        while i < fixed {
            let from = i.min(last);
            put_four(d.add(from), src.add(from), high);
            i += 4;
        }
        while i < numhits {
            let from = i.min(last);
            put_four(d.add(from), src.add(from), high);
            i += 4;
        }
    }
    (d.offset_from_unsigned(dest) as i32, stop)
}

/// The scan of one range of a compacted table with the candidates from presence bytes.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,popcnt"))]
#[allow(clippy::too_many_arguments)]
pub(crate) unsafe fn scan_compact<const LONG: usize>(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    presence: &XPresence,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }
    assert!(array_size >= 0 && offset_pairs.len() >= array_size as usize + X_SCAN_BYTE_SLACK);
    assert_eq!(rank.len(), lookup.pv.len());
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), 3, s_range);
    let pv = lookup.pv.as_ptr();
    let rank = rank.as_ptr();
    let cells = lookup.backbone.as_ptr();
    let cell_of = |ix: usize| unsafe {
        let word = ix >> PV_ARRAY_BTS;
        let below = *pv.add(word) & ((1u32 << (ix & PV_ARRAY_MASK)) - 1);
        cells.add(*rank.add(word) as usize + below.count_ones() as usize)
    };
    let mut index = [MaybeUninit::<u16>::uninit(); X_BLOCK];
    let mut cand = [MaybeUninit::<XOff>::uninit(); X_BLOCK];
    let dest = offset_pairs.as_mut_ptr();
    let mut total = 0;
    let mut block_first = s_first;
    while block_first <= s_last {
        let block_last = s_last.min(block_first + X_BLOCK - 1);
        let named = block_first + base as usize;
        let n = candidates_vector::<XOff, true>(
            &subject[block_first..block_last + 3],
            presence,
            &mut index,
            &mut cand,
            named,
        );
        let (t, stop) = copy_two::<LONG>(
            cell_of,
            lookup.overflow.as_ptr(),
            dest,
            &index,
            &*(&cand as *const [MaybeUninit<XOff>; X_BLOCK]).cast::<[MaybeUninit<u32>; X_BLOCK]>(),
            n,
            0,
            named,
            total,
            array_size,
        );
        total = t;
        if let Some(s_off) = stop {
            s_range[1] = (s_off - base) as i32;
            return total;
        }
        block_first = block_last + 1;
    }
    s_range[1] = (s_last + 1) as i32;
    total
}
