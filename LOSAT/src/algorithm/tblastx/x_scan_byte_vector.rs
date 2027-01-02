//! The vector forms of the scan on presence bytes (`x_scan_byte.rs`, whose module text describes
//! them): the candidate stage with its list by masks (LOSAT_X_LISTSTEP), the copy stage with its
//! chain runs, and the copies on held pointers (LOSAT_X_COPYHOLD, LOSAT_X_COPYTWO). One code for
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
    /// The vector copy stage of this entry: `copy_vector` for `u16`, `copy_two` when `TWO`, else
    /// `copy_hold`, for `XOff`.
    ///
    /// # Safety
    /// As `copy_block`; the CPU has the vector forms.
    #[allow(clippy::too_many_arguments)]
    unsafe fn copy_of<const TWO: bool>(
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
    unsafe fn copy_of<const TWO: bool>(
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
    unsafe fn copy_of<const TWO: bool>(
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
        if TWO {
            return copy_two(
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
    copy_block::<u16, true>(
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
    copy_block_hold(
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
unsafe fn copy_block_hold(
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
            write_chain::<true>(table, d, cell, numhits as usize, s_off);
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
            write::<true>(table, d, cell, numhits as usize, s_off);
            d = d.add(numhits as usize);
        }
        c = c.add(1);
    }
    (d.offset_from_unsigned(dest) as i32, None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:91-123 (cited at
// `copy_block`)
/// LOSAT_X_COPYTWO: the vector copy stage of a list of subject offsets in two steps, without a
/// branch on whether a cell's hits are its own entries or a chain of the overflow array: the same
/// pairs in the same order, the same total and the same stopping word as `copy_block_hold`.
///
/// Up to the block's first larger cell the cells of up to `AA_HITS_PER_CELL` hits are written by
/// the loop of `copy_block_hold` (while its room holds), so a table whose candidates are such cells
/// pays for no second step. From there on, the first step writes every candidate's cell as four
/// pairs, its entries and then its hit count (`put_cell`), and lists where the pairs of a larger
/// cell start. For a cell with its own entries these are its pairs (the next cell's overwrite the
/// rest). A larger cell has four pairs or more, so what the first step wrote is still there in the
/// second, which reads the chain's cursor, its hit count and the subject offset from it and writes
/// the chain's pairs in their place, four at a time: the first `X_CHAIN_FIXED` whatever the count,
/// each four moved back to end at the chain's last hit where it would pass it, and the rest by
/// loops over the count, eight a step and then the last fours moved back in the same way.
///
/// # Safety
/// As `copy_block` with `VECTOR`; the chain of a cell of more than `AA_HITS_PER_CELL` hits lies in
/// the overflow array of `table`.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_two(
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
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,100 (as
    // `copy_block_hold`: the room for three hits of every candidate left)
    if AA_HITS_PER_CELL * end.offset_from_unsigned(c) <= lim.offset_from_unsigned(d) {
        loop {
            if c == end {
                return (d.offset_from_unsigned(dest) as i32, None);
            }
            let cell = table.backbone.add(*at_s.wrapping_add(*c as usize) as usize);
            let numhits = (*cell).num_used as usize;
            if numhits > AA_HITS_PER_CELL {
                break;
            }
            write_cell_hold(d, cell, c);
            d = opaque_entry(d.add(numhits));
            c = c.add(1);
        }
    }
    // Where the pairs of the larger cells start: at most one for each candidate.
    let mut long = [MaybeUninit::<*mut BlastOffsetPair>::uninit(); X_BLOCK];
    let long = long.as_mut_ptr().cast::<*mut BlastOffsetPair>();
    let mut l = long;
    let mut stop = None;
    while c != end {
        let cell = table.backbone.add(*at_s.wrapping_add(*c as usize) as usize);
        let numhits = (*cell).num_used as usize;
        debug_assert!(d <= lim && numhits > 0);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
        // (`numhits > array_size - totalhits`, on the room: a pointer past the array could wrap on a
        // 32-bit target)
        if numhits > lim.offset_from_unsigned(d) {
            stop = Some(*c);
            break;
        }
        // One hit or more fits before `lim`, so the four pairs end at most three after it, inside
        // the slack; `l` has moved on at most once for each candidate before this one.
        write_cell_hold(d, cell, c);
        l.write(d);
        l = opaque_entry(l.add(usize::from(numhits > AA_HITS_PER_CELL)));
        d = opaque_entry(d.add(numhits));
        c = c.add(1);
    }
    let mut at = long;
    while at != l {
        // The pairs of a cell of four hits or more, all before `lim`: the first step wrote its
        // first four, and its later writes start after the cell's pairs. Every `from + 4 <=
        // numhits`, so each load and store stays inside the chain and the cell's pairs.
        let d = *at;
        at = at.add(1);
        let s_off = (*d).s_off;
        let numhits = (*d.add(AA_HITS_PER_CELL)).q_off as usize;
        let cursor = BackboneCell::x_cursor_from((*d).q_off, (*d.add(1)).q_off);
        debug_assert!(numhits > AA_HITS_PER_CELL && cursor + numhits <= table.overflow_len);
        let src = table.overflow.add(cursor);
        let high = chain_offsets(s_off);
        let last = numhits - 4;
        put_four(d, src, high);
        let mut i = 4;
        // A fixed count: the loop is unrolled and has no branch on `numhits`.
        while i < X_CHAIN_FIXED {
            let from = i.min(last);
            put_four(d.add(from), src.add(from), high);
            i += 4;
        }
        // Most chains of a short query's table end here, after one test.
        if numhits <= X_CHAIN_FIXED {
            continue;
        }
        // One four more, so that a chain that ends in it takes the tests of a loop of fours.
        let from = i.min(last);
        put_four(d.add(from), src.add(from), high);
        i += 4;
        if numhits <= i {
            continue;
        }
        // A long chain's hits, eight a step with one test and no `min`: most of the hits of a long
        // query's table lie here.
        while i + 8 <= numhits {
            put_four(d.add(i), src.add(i), high);
            put_four(d.add(i + 4), src.add(i + 4), high);
            i += 8;
        }
        while i < numhits {
            let from = i.min(last);
            put_four(d.add(from), src.add(from), high);
            i += 4;
        }
    }
    (d.offset_from_unsigned(dest) as i32, stop)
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
/// `write_chain` with four pairs written at once (`put_four`). A chain that has `X_CHAIN_RUN` query
/// offsets inside the overflow array from its start writes its first `X_CHAIN_RUN` pairs without
/// reading its hit count, and loops only past them.
///
/// # Safety
/// As `write_chain`; the CPU has the vector forms.
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[inline]
pub(super) unsafe fn write_chain_vector(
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
    if cursor + X_CHAIN_RUN <= table.overflow_len {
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
