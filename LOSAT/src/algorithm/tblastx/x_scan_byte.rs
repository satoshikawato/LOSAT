//! EXPERIMENT (LOSAT_X_TBNSCANBYTE): tblastn's lookup scan with the table indexes of a block of
//! words made at once and their presence read from one byte per index, and the hits of a block
//! copied with one capacity test.
//!
//! The module lives in tblastx, the lowest program that scans with it (tblastx's dense unit-group
//! tables, LOSAT_X_TBXSCANBYTE; tblastn's units; blastx's direct loop), so that every caller reaches
//! it down the layering of `tests/check_program_edges.py`; it reads only tblastx's lookup table.
//!
//! NCBI's scan (c++/src/algo/blast/core/blast_aascan.c:75-127, `s_BlastAaScanSubject`, kept as
//! `tblastx/blast_aascan.rs` `s_blast_aa_scan_subject_one_range`) rolls the index of the next word
//! from the one before (`ComputeTableIndexIncremental`), tests its presence-vector bit and copies
//! the word's hits when the offset array has room. The branch-free scan (`tblastx/x_aascan_bf.rs`) takes the
//! branch on the bit away, in blocks of `X_BLOCK` words; on a genome searched with one protein
//! (HsG_p1 x hsap_dna `-db`, n1) the scan was still 55-58 % of the cycles, 5.38 cycles per word,
//! with the rolling index a chain from word to word (line F probe P3, v4-F/REPORT.md).
//!
//! For a table of word size 3 and 5-bit letters (tblastn's, `fits`) the index of the word at `s`
//! is `(subject[s] << 10 | subject[s + 1] << 5 | subject[s + 2]) & 0x7fff`: the rolled index is
//! `((index << 5) | letter) & mask`, and the letters before `s` are shifted past bit 14 and masked
//! away, so both give the same number for any bytes. Here each block's indexes are made from the
//! letters directly, 16 at a time with AVX2 (or by a plain loop), with no chain between words. Its
//! candidates are listed from `presence`, the presence vector with one byte per index (1 where
//! `pv` has the bit, 0 elsewhere, 32 KB for the 15-bit index space), so the test is one load
//! instead of a load, a shift and a mask. Indexes past the backbone read 0 and are never
//! candidates.
//!
//! The copy then takes the block's candidates in position order, as NCBI's loop does, each once.
//! While three hits for every candidate left in the block fit in the offset array (one test, made
//! again only after a cell of more hits), the hits of a cell of up to `AA_HITS_PER_CELL` are
//! written without the capacity test, as three pairs of one 8-byte store each (with AVX2 four pairs
//! in one 32-byte store: the cell broadcast, one `vpermd`, one `vpblendd` with the subject offset)
//! of which the first `num_used` count. A cell of more hits, and every candidate met while the
//! block could fill the array, takes NCBI's test; a larger cell's hits are then written four pairs
//! at a time from the overflow array. When a word's hits do not fit, `s_range[1]` is that word's
//! position and the scan returns, so the next call resumes there. The offset pairs and the
//! `s_range` values of every call are NCBI's (the words after the stop were looked at but not
//! used; the next call looks at them again, as with the branch-free scan).
//!
//! EXPERIMENT (LOSAT_X_TBNSCANRESUME): the unit path keeps the block where a call stops (its
//! indexes, its candidates and the word that did not fit, `XScanHeldOf`), and the next call of the
//! same range copies on from that candidate instead of making the block's candidates again
//! (`x_scan_one_range_held`; the copy loop is the one above). A stop then costs a call, not a
//! block of words, and the unit path gives the offset array NCBI's size, 4096 + the longest chain
//! (`search_seed.rs` `x_scan_unit`; `lookup_wrap.c:264-266`; at most the plan's size), instead of
//! `LOSAT_X_TBNPAIRCAP`'s 32768 + it. The pairs and the `s_range` of every call are still NCBI's.
//!
//! EXPERIMENT (LOSAT_X_CHAINRUN): with the AVX2 forms, a cell of more than `AA_HITS_PER_CELL` hits
//! (a chain in the overflow array) is written as one run of `X_CHAIN_RUN` pairs, six 32-byte stores
//! with no test between them, when the overflow array holds `X_CHAIN_RUN` query offsets from the
//! chain's start; the chain's hits after the run are written four pairs at a time, as before, and a
//! chain nearer the array's end takes the copy before. The copy before loops over every chain four
//! pairs at a time, and the end of that loop, set by the cell's hit count, which changes from
//! candidate to candidate, is a mispredicted branch for most chains: on BUSCO's eukaryota
//! ancestral variants x the yeast genome (`-db`, one thread; 1.26 G candidate words of 11.9 hits on
//! average, 84 % of them chains, 76 % of at most 16 hits) 69 % of the search's 2.48 G mispredicted
//! branches were in the copy, which took 31 % of the cycles at 1.1 instructions per cycle. The run
//! covers 88 % of the chains there. A cell of up to `AA_HITS_PER_CELL` hits keeps its one store, so
//! a table whose candidates are such cells (one protein x the human genome: 99.9 % of 1.23 G
//! candidates) runs the copy before. The pairs past a cell's hits are not part of the result, as
//! before, and every call returns the same pairs and `s_range` (unit test
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`). On a CPU without AVX2 or POPCNT and with
//! the plain loops nothing changes. `LOSAT_X_CHAINRUN=0` runs the copy before.
//!
//! EXPERIMENT (LOSAT_X_LISTSTEP): with the AVX2 forms, the candidate list of a block is written
//! `X_LIST_STEP` words a step by masks (`list_mask`) instead of a word a step (`list`). `list`
//! writes each word's position at the entry pointer and moves the pointer on by the word's presence
//! byte: per word a presence load, a store and a pointer add that the next store's address waits
//! for, a chain of one add per word through the whole block. `list_mask` reads the eight presence
//! bytes of a step and sums them into the step's mask (bit `j` = word `j`), reads the positions of
//! the mask's set bits from a table of 256 rows (`X_MASK_POS`, 2 KiB), writes the step's eight
//! entries (the step's first position plus those positions) in one 16-byte store at the entry
//! pointer, and moves the pointer on by the mask's population count: per step the eight presence
//! loads stay (summed into the mask by adds off the pointer's chain), and one table load, one
//! store, one POPCNT and one pointer add replace eight stores and eight dependent pointer adds, at
//! any density of candidates. The entries past a step's set bits are written too; they lie inside
//! `cand` (a step's entries end at most at its last word) and are overwritten by the next steps'
//! entries or lie past the block's count, which bounds every read of the list (`n`: the copy stage
//! reads `cand[..n]`). Empty `asm!`s (no instruction; `opaque_entry`, `opaque_bits`) keep every
//! store's address the pointer alone (unrolled, LLVM folds the adds into the next stores'
//! addresses, which the workstation's Ice Lake cores issue as two µops instead of one) and the mask
//! two sums of four bytes. The count takes POPCNT, which every CPU with AVX2 has: the AVX2 forms
//! run where the CPU has both (`avx2_detected`). The candidates and their order are those of `list`
//! (unit tests `list_forms_equal_the_presence_bytes_at_every_density`,
//! `indexes_and_presence_equal_the_rolled_index_and_pv`). The plain loops (every other CPU) keep
//! `list`. `LOSAT_X_LISTSTEP=0` takes `list` with the AVX2 forms too. Before the
//! mask form (2026-11-23 to 2026-12) the switch wrote a step's words one store and one pointer add
//! each (`list_steps`); one protein x the human genome (`-db`, one core, ws A/B against dev
//! a46dc6c07b) takes cycles x0.979 (instructions x0.951) of that form by masks.
//!
//! EXPERIMENT (LOSAT_X_COPYHOLD): with the AVX2 forms, a block's candidate list holds the words'
//! subject offsets (`XOff`, a `u32`) instead of their positions in the block (`u16`), in both list
//! forms, and the AVX2 copy stage (`copy_block_hold`) holds its pointers through the whole block:
//! `c` the next candidate's entry and `d` the next pair, with the end of the list and the end of
//! the offset array as pointers set once. NCBI's two tests become pointer differences of the same
//! values (the room of `room_for_rest` is `AA_HITS_PER_CELL * (end - c) <= lim - d`, the test of a
//! cell `numhits > lim - d`: `d - dest` is the total and `end - c` the candidates left), and the
//! total is made from `d` only where the copy returns. A cell of up to `AA_HITS_PER_CELL` hits
//! reads its index through the index array moved back by the block's first offset (`at_s`) and
//! broadcasts its pairs' subject offset from the list entry (`write_cell_hold`); a larger cell (a
//! chain) is tested and written on the same pointers, and the loop goes on from the next candidate
//! with no count made or read. The copy before (`copy_block` with the AVX2 writes) runs its cells
//! of up to `AA_HITS_PER_CELL` hits on counts, makes the pair's address from the total and the
//! subject offset from the block's first offset for every candidate, and computes the room again
//! after each chain; a form that ran the small cells on pointers but turned them back into counts
//! at each chain and made them again after it (probe a8727e2f69) cost 15 instructions a chain (40
//! BUSCO proteins x the yeast genome, `-db`, one core: cycles +2.8 %). Every block, cell and chain
//! takes the same code whatever the table or subject. One core on the workstation, against the
//! copy before (probe 2fe72f2b18, warm-up + 5 rounds): one protein x the human genome (`-db`)
//! cycles -3.85 %, the 40 BUSCO proteins -0.46 %, the other cases within the copy's spread. The
//! candidates, their order, the pairs and `s_range` of every call, the word where a full offset
//! array stops the call and the resumption of its block are those of the copy before (unit tests
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`,
//! `the_copy_stage_equals_ncbis_statements_at_every_exit`,
//! `list_forms_equal_the_presence_bytes_at_every_density`, which run both list entries in one
//! build). The plain loops (every CPU without AVX2 or POPCNT) keep the positions and
//! the copy before. `LOSAT_X_COPYHOLD=0` takes the copy before with the AVX2 forms too. The list
//! entry is chosen where a held block is made (`x_list_offsets`): once per unit in the tblastn
//! unit path (`search_seed.rs` `x_scan_unit_of`), once per call of `x_scan_one_range_byte`. The
//! block is made in place, as a variable of its entry's type (`XScanHeldOf<u16>` or
//! `XScanHeldOf<XOff>`), so no held block is moved or copied, and each entry's scan is code of
//! its own (`XScanHeldRef`, `x_scan_one_range_held`).
//!
//! The offset array must have `X_SCAN_BYTE_SLACK` entries after `array_size`; the entries past the
//! returned count are not part of the result. `presence` depends on the lookup table only; the
//! first thread that asks for a table decides whether the scan takes it, builds it once if so, and
//! every thread reads it (`presence_bytes`).
//!
//! Probe and source of the form: line F s3 P3 V2 (candidates) and s5 P3b arm 7 (copy),
//! `exp/f2-tbn-scan` ff918e61: HsG_p1 x hsap_dna `-db` n1 whole-run cycles x0.703 of dev, with
//! the offset pairs and `s_range` of every call and the output equal.
//!
//! Both stages have an AVX2 form and a plain-loop form (the same values; the plain index loop is
//! left to the compiler's vectorizer). On the workstation (one core, the scan before this switch =
//! the branch-free scan) the AVX2 forms take x0.75 of the time of one protein x the human genome
//! and x0.98-0.99 where most words are candidates (many proteins x a genome, 55 proteins x 16S);
//! the plain loops take x0.79 and x0.83 (the LOSAT Web serial reactor, one protein x E. coli) of
//! the time where few words are candidates, but x1.01-1.06 where most are: their copy of a cell's
//! hits costs more than the copy before. So by default the switch takes the AVX2 forms where the
//! CPU has AVX2 and POPCNT, and elsewhere the plain loops for sparse tables only: those where at
//! most three tenths of the backbone cells have hits (`X_SPARSE_TENTHS`; decided from
//! `pv` before any presence bytes are built). The first k proteins of AP027131 x E. coli (one core): the plain loops against
//! the scan before took x0.84-0.95 in the LOSAT Web serial reactor and cycles x0.84-0.90 on x86-64
//! at a fill of 0.09-0.24 (k = 1-8), x1.00 and x0.95 at 0.34 (k = 16), and x1.02-1.03 and
//! x0.99-1.00 at 0.42-0.46.
//!
//! The switch is read once. It is in the strict set (`utils/xswitch.rs`): on unless
//! `LOSAT_X_TBNSCANBYTE=0`; on, it takes the AVX2 forms of both stages on x86-64 with AVX2 and
//! POPCNT and the plain loops for sparse tables on every other CPU (on aarch64, Neoverse-N2, one
//! protein x the fly genome `-db` took x0.84 of the cycles). `LOSAT_X_TBNSCANBYTE=2` takes the plain
//! loops on any CPU for every table, `=3` the plain loops for sparse tables on any CPU. A table of
//! another shape, and without AVX2 or POPCNT a table that is not sparse, is scanned as before (the
//! branch-free scan of `tblastx/x_aascan_bf.rs`). With `LOSAT_X_STATS` set, `main` prints
//! `[X_STATS] TBNSCANBYTE units= calls= avx2= runs= steps= holds=` (the units scanned this way,
//! their scan calls, whether the AVX2 forms ran, and the calls that wrote chains as runs,
//! LOSAT_X_CHAINRUN, listed by masks, LOSAT_X_LISTSTEP, and listed subject offsets and copied on
//! held pointers, LOSAT_X_COPYHOLD).
//!
//! EXPERIMENT (LOSAT_X_BXSCANBYTE): blastx's direct seed loop (`blastx/x_seed_scan.rs`) scans its
//! standard table (word size 3, 5-bit letters: every one `fits`) with `x_scan_one_range_byte` too,
//! under its own switch of the same values and CPU policy (`x_mode`). Its presence bytes are built
//! once per table and kept with it (`x_table_presence`; blastx's `Lookup`).

use crate::algorithm::tblastx::blast_aascan::{
    assert_scan_range_bounds, BlastOffsetPair, XNoBase, XScanBase,
};
use crate::algorithm::tblastx::lookup::{
    BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): subject words whose indexes are made before their hits are
/// copied.
const X_BLOCK: usize = 256;

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the index mask of a table of word size 3 and 5-bit letters.
const X_MASK: usize = (1 << 15) - 1;

/// EXPERIMENT (LOSAT_X_CHAINRUN): the pairs written for a chain before its hit count is read.
const X_CHAIN_RUN: usize = 24;
const _: () = assert!(X_CHAIN_RUN.is_multiple_of(4) && X_CHAIN_RUN > AA_HITS_PER_CELL + 1);

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): offset-array entries needed after `array_size`. A cell of up
/// to `AA_HITS_PER_CELL` hits is written as `AA_HITS_PER_CELL + 1` pairs, a chain of `n` hits as
/// `n` rounded up to four, or as at least `X_CHAIN_RUN` (LOSAT_X_CHAINRUN): a chain is written only
/// where its `n > AA_HITS_PER_CELL` hits fit, so its run ends at most `X_CHAIN_RUN -
/// (AA_HITS_PER_CELL + 1)` entries after `array_size`.
pub(crate) const X_SCAN_BYTE_SLACK: usize = X_CHAIN_RUN - (AA_HITS_PER_CELL + 1);
const _: () = assert!(X_SCAN_BYTE_SLACK > AA_HITS_PER_CELL);

/// A table is sparse when at most `X_SPARSE_TENTHS` tenths of its backbone cells have hits
/// (presence bytes of 1): the plain loops then win (`XScanByte::Sparse`).
const X_SPARSE_TENTHS: usize = 3;

// No NCBI counterpart: the type of a list entry; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_COPYHOLD): a word's subject offset as the entry of a block's candidate list
/// (module text): the copy that holds its pointers through the block (`copy_block_hold`) reads it.
/// `repr(transparent)`: a list of them is a list of `u32`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(transparent)]
pub(crate) struct XOff(u32);

// No NCBI counterpart: the type of a list entry; the candidates and their order are NCBI's.
/// An entry of a block's candidate list: the word's position in its block (`u16`; the plain loops,
/// and the AVX2 forms with `LOSAT_X_COPYHOLD=0`) or its subject offset (`XOff`; the AVX2 forms,
/// LOSAT_X_COPYHOLD).
trait XCand: Copy {
    /// The list by masks: the entries of a step's eight words, in one vector.
    #[cfg(target_arch = "x86_64")]
    type Lanes: Copy;
    /// The entry of word `k` of the block that starts at `block_first`.
    fn of(k: usize, block_first: usize) -> Self;
    /// The word's position in the block that starts at `block_first`.
    fn word(self, block_first: usize) -> usize;
    /// The word's subject offset (its block starts at `block_first`).
    fn s_off(self, block_first: usize) -> u32;
    /// The list by masks: the lanes of the first step of the block that starts at `block_first`
    /// (the entries of its first word, `X_LIST_STEP` of them).
    ///
    /// # Safety
    /// AVX2 must be there.
    #[cfg(target_arch = "x86_64")]
    unsafe fn lanes(block_first: usize) -> Self::Lanes;
    /// The list by masks: the lanes of the next step (`X_LIST_STEP` words on).
    ///
    /// # Safety
    /// AVX2 must be there.
    #[cfg(target_arch = "x86_64")]
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes;
    /// The list by masks: writes at `out` the eight entries `lanes + at[j]` in one store.
    ///
    /// # Safety
    /// `out` has eight entries to write; `at` is a row of `X_MASK_POS`; AVX2 must be there.
    #[cfg(target_arch = "x86_64")]
    unsafe fn put_lanes(out: *mut Self, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]);
    /// The AVX2 copy stage of this entry: `copy_avx2` (`copy_avx2_run` when `RUN`) for `u16`,
    /// `copy_hold_avx2` (`copy_hold_avx2_run`) for `XOff`.
    ///
    /// # Safety
    /// As `copy_block`; AVX2 must be there.
    #[cfg(target_arch = "x86_64")]
    #[allow(clippy::too_many_arguments)]
    unsafe fn copy_avx2_of<const RUN: bool>(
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

impl XCand for u16 {
    #[cfg(target_arch = "x86_64")]
    type Lanes = std::arch::x86_64::__m128i;
    #[inline(always)]
    fn of(k: usize, _block_first: usize) -> u16 {
        k as u16
    }
    #[inline(always)]
    fn word(self, _block_first: usize) -> usize {
        self as usize
    }
    #[inline(always)]
    fn s_off(self, block_first: usize) -> u32 {
        (block_first + self as usize) as u32
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn lanes(_block_first: usize) -> Self::Lanes {
        std::arch::x86_64::_mm_set1_epi16(0)
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes {
        use std::arch::x86_64::*;
        _mm_add_epi16(lanes, _mm_set1_epi16(X_LIST_STEP as i16))
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn put_lanes(out: *mut u16, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]) {
        put_lanes16(out, lanes, at)
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn copy_avx2_of<const RUN: bool>(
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
            return copy_avx2_run(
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
        copy_avx2(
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

impl XCand for XOff {
    #[cfg(target_arch = "x86_64")]
    type Lanes = std::arch::x86_64::__m256i;
    #[inline(always)]
    fn of(k: usize, block_first: usize) -> XOff {
        XOff((block_first + k) as u32)
    }
    #[inline(always)]
    fn word(self, block_first: usize) -> usize {
        self.0 as usize - block_first
    }
    #[inline(always)]
    fn s_off(self, _block_first: usize) -> u32 {
        self.0
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn lanes(block_first: usize) -> Self::Lanes {
        lanes32(block_first as u32)
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn lanes_on(lanes: Self::Lanes) -> Self::Lanes {
        lanes32_on(lanes)
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn put_lanes(out: *mut XOff, lanes: Self::Lanes, at: *const [u8; X_LIST_STEP]) {
        put_lanes32(out.cast::<u32>(), lanes, at)
    }
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    unsafe fn copy_avx2_of<const RUN: bool>(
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
        if RUN {
            return copy_hold_avx2_run(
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
        copy_hold_avx2(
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

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): how the unit path scans a table that `fits`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum XScanByte {
    /// As before the switch (the branch-free scan of `tblastx/x_aascan_bf.rs`).
    Off,
    /// `x_scan_one_range_byte`; `avx2` = the AVX2 forms of both stages.
    On { avx2: bool },
    /// `x_scan_one_range_byte` with the plain loops for a sparse table (`presence_bytes`), as
    /// before for the others.
    Sparse,
}

impl XScanByte {
    /// Whether `x_scan_one_range_byte` runs.
    pub(crate) fn on(self) -> bool {
        self != XScanByte::Off
    }
}

// No NCBI counterpart: reads LOSAT_X_TBNSCANBYTE once and detects AVX2 and POPCNT; it does not
// change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the scan of the unit path. LOSAT_X_TBNSCANBYTE is a switch of
/// the strict set, on unless it is `0`. On, it takes the AVX2 forms where the CPU has AVX2 and
/// POPCNT, and elsewhere the plain loops for sparse tables only (the plain loops lose where most
/// words are candidates, see the module text); `2` takes the plain loops on any CPU and table, `3`
/// the plain loops for sparse tables on any CPU.
pub(crate) fn x_scan_byte() -> XScanByte {
    static MODE: std::sync::OnceLock<XScanByte> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| x_mode("LOSAT_X_TBNSCANBYTE"))
}

// No NCBI counterpart: reads a switch and detects AVX2 and POPCNT; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE, LOSAT_X_BXSCANBYTE, LOSAT_X_TBXSCANBYTE): the scan that the
/// strict-set switch `name` (one of these three) asks for on this CPU, read now (the callers keep
/// it): `x_scan_byte`'s values.
pub(crate) fn x_mode(name: &str) -> XScanByte {
    let value = crate::utils::xswitch::value(name, 1..=3, 1);
    let avx2 = !matches!(value, Some(2 | 3)) && avx2_detected();
    if probe() & 8 != 0 && value == Some(1) {
        return XScanByte::On { avx2 };
    }
    if value == Some(2) || (value.is_some() && avx2) {
        XScanByte::On { avx2 }
    } else if value.is_some() {
        XScanByte::Sparse
    } else {
        XScanByte::Off
    }
}

// No NCBI counterpart: detects CPU features; it does not change any value NCBI computes.
/// Whether this machine has AVX2 and POPCNT, which the AVX2 forms take (`list_mask` counts a step's
/// candidates with POPCNT; every CPU with AVX2 has it, so a CPU with AVX2 and without POPCNT takes
/// the forms of one without AVX2). Always false off x86-64.
pub(crate) fn avx2_detected() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): whether `x_scan_one_range_byte` can scan this table (word
/// size 3, 5-bit letters, a 15-bit mask).
pub(super) fn fits(lookup: &BlastAaLookupTable) -> bool {
    lookup.word_length == 3 && lookup.charsize == 5 && lookup.mask as usize == X_MASK
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the presence bytes of a table (`build_presence`), one byte
/// per index of the 15-bit space, each 0 or 1, and the backbone length of that table: the bytes
/// at and past it are 0. Only `build_presence` makes them, so the scan may move its list of
/// candidates on by a word's byte without a test (`list`), and reads the cell of a candidate
/// unchecked in a table of at least `cells` cells (`XByteTable::new` checks that once, and an
/// `XScanHeldOf` scans that one checked pair for its life).
#[derive(Clone)]
pub(crate) struct XPresence {
    bytes: Arc<[u8; X_MASK + 1]>,
    cells: usize,
}

impl std::ops::Deref for XPresence {
    type Target = [u8; X_MASK + 1];

    fn deref(&self) -> &Self::Target {
        &self.bytes
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the presence vector of `lookup` with one byte per index of
/// the 15-bit space: 1 where `pv` has the bit and the backbone has the cell, 0 elsewhere (a bit is
/// set only for a cell with hits, so this is `pv`; the second test keeps every candidate's cell
/// inside the backbone whatever `pv` holds).
fn build_presence(lookup: &BlastAaLookupTable) -> XPresence {
    let pv = lookup.x_backbone_pv();
    let bytes: Arc<[u8]> = (0..=X_MASK)
        .map(|ix| {
            let bit = pv
                .get(ix >> PV_ARRAY_BTS)
                .map_or(0, |word| ((word >> (ix & PV_ARRAY_MASK)) & 1) as u8);
            if ix < lookup.backbone.len() {
                bit
            } else {
                0
            }
        })
        .collect();
    XPresence {
        bytes: bytes.try_into().expect("one byte per index"),
        cells: lookup.backbone.len(),
    }
}

/// A table, the mode that asked, and the table's presence bytes, `None` for a table that the mode
/// leaves to the scan before (`x_table_takes`; no bytes are built for it). The `Weak` keeps the
/// table's allocation, so no other table can have its address while the entry is kept.
type PresenceEntry = (
    std::sync::Weak<BlastAaLookupTable>,
    XScanByte,
    Option<XPresence>,
);

/// The entry `presence_bytes` gave last on this thread (its bytes are those of `SHARED`).
type KeptPresence = Option<PresenceEntry>;

thread_local! {
    /// The presence bytes this thread read last (`KeptPresence`).
    static PRESENCE: std::cell::RefCell<KeptPresence> = const { std::cell::RefCell::new(None) };
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:95-140
// NCBI's presence vector is part of its table, one array that every search thread reads. These
// are the presence bytes of the live tables, one array per table that every thread reads: an
// entry whose table is gone goes when a thread next looks up a table. It does not change any value
// NCBI computes.
static SHARED: std::sync::Mutex<Vec<PresenceEntry>> = std::sync::Mutex::new(Vec::new());

// No NCBI counterpart: the presence vector in another layout, made once per table; it does not
// change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the presence bytes of `lookup` (see `build_presence`) if
/// `mode` scans it on them (`x_table_takes`), decided and built by the first thread that asks for
/// this table and read by every thread after it (`SHARED`); a thread asks again only when it saw
/// another table last.
pub(super) fn presence_bytes(
    mode: XScanByte,
    lookup: &Arc<BlastAaLookupTable>,
) -> Option<XPresence> {
    PRESENCE.with(|kept| {
        let mut kept = kept.borrow_mut();
        if let Some((table, asked, bytes)) = &*kept {
            if table.as_ptr() == Arc::as_ptr(lookup) && *asked == mode {
                return bytes.clone();
            }
        }
        let bytes = shared_presence(mode, lookup);
        *kept = Some((Arc::downgrade(lookup), mode, bytes.clone()));
        bytes
    })
}

// No NCBI counterpart: finds or makes the entry of `SHARED`; it does not change any value NCBI
// computes.
/// The `SHARED` entry of `lookup` for `mode`, made now if there is none; the entries of tables that
/// are gone go first.
fn shared_presence(mode: XScanByte, lookup: &Arc<BlastAaLookupTable>) -> Option<XPresence> {
    let mut shared = SHARED
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    shared.retain(|(table, _, _)| table.strong_count() > 0);
    if let Some((_, _, bytes)) = shared
        .iter()
        .find(|(table, asked, _)| table.as_ptr() == Arc::as_ptr(lookup) && *asked == mode)
    {
        return bytes.clone();
    }
    let bytes = x_table_presence(mode, lookup);
    shared.push((Arc::downgrade(lookup), mode, bytes.clone()));
    bytes
}

// No NCBI counterpart: chooses LOSAT's scan; it does not change any value NCBI computes.
/// Whether at most `X_SPARSE_TENTHS` tenths of the backbone cells of `lookup` have hits.
fn sparse(lookup: &BlastAaLookupTable) -> bool {
    presence_ones(lookup) * 10 <= lookup.backbone.len() * X_SPARSE_TENTHS
}

// No NCBI counterpart: counts the presence bits of `lookup`; it does not change any value NCBI
// computes.
/// The ones `build_presence` would write for `lookup`: the bits of `pv` at the indexes of the
/// 15-bit space inside the backbone.
fn presence_ones(lookup: &BlastAaLookupTable) -> usize {
    let end = lookup.backbone.len().min(X_MASK + 1);
    lookup
        .x_backbone_pv()
        .iter()
        .enumerate()
        .map(|(w, &word)| {
            let first = w << PV_ARRAY_BTS;
            let bits = end.saturating_sub(first).min(PV_ARRAY_MASK + 1);
            let mask = if bits > PV_ARRAY_MASK {
                u32::MAX
            } else {
                (1u32 << bits) - 1
            };
            (word & mask).count_ones() as usize
        })
        .sum()
}

// No NCBI counterpart: chooses LOSAT's scan; it does not change any value NCBI computes.
/// Whether `mode` scans `lookup` on presence bytes (it is on, the table `fits`, and it is sparse if
/// `mode` asks), decided from `pv`, so that no bytes are built for a table that keeps the scan
/// before. tblastx's unit-group tables (LOSAT_X_TBXSCANBYTE) ask here and build the bytes once
/// the query batch's tables are made (`x_build_presence`).
pub(crate) fn x_table_takes(mode: XScanByte, lookup: &BlastAaLookupTable) -> bool {
    mode.on() && fits(lookup) && (mode != XScanByte::Sparse || sparse(lookup))
}

// No NCBI counterpart: the presence vector in another layout; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): the presence bytes of a table that `fits` (`build_presence`),
/// for a caller that decided with `x_table_takes`.
pub(crate) fn x_build_presence(lookup: &BlastAaLookupTable) -> XPresence {
    debug_assert!(fits(lookup), "presence bytes of a table that does not fit");
    build_presence(lookup)
}

// No NCBI counterpart: chooses LOSAT's scan; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the presence bytes for `x_scan_one_range_byte` when `mode`
/// scans `lookup` this way (it is on, the table `fits`, and it is sparse if `mode` asks), else
/// `None` (the scan before).
pub(crate) fn x_presence(mode: XScanByte, lookup: &Arc<BlastAaLookupTable>) -> Option<XPresence> {
    if !mode.on() || !fits(lookup) {
        return None;
    }
    presence_bytes(mode, lookup)
}

// No NCBI counterpart: the presence vector in another layout, made once per table; it does not
// change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_BXSCANBYTE): the presence bytes of `lookup` (see `build_presence`) if `mode`
/// scans it on them (`x_table_takes`), else `None` (the scan before; no bytes are built), for a
/// caller that keeps them with the table (blastx's `Lookup`).
pub(crate) fn x_table_presence(mode: XScanByte, lookup: &BlastAaLookupTable) -> Option<XPresence> {
    x_table_takes(mode, lookup).then(|| build_presence(lookup))
}

// No NCBI counterpart: LOSAT_X_STATS counters; they do not change any value NCBI computes.
/// Units scanned by `x_scan_one_range_byte`, their scan calls, the calls whose AVX2 copy wrote
/// chains as runs (`[0]`, `[1]`, `[2]`; LOSAT_X_CHAINRUN), the calls whose AVX2 candidate stage
/// listed by masks (`[3]`, `steps=`; LOSAT_X_LISTSTEP), and the calls whose AVX2 forms listed
/// subject offsets and copied on held pointers (`[4]`, `holds=`; LOSAT_X_COPYHOLD).
static COUNTS: [AtomicU64; 5] = [const { AtomicU64::new(0) }; 5];

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): counts one unit and its `calls` for the
/// `[X_STATS] TBNSCANBYTE` line (`LOSAT_X_STATS` set).
pub(crate) fn x_count_unit(calls: u64) {
    if crate::algorithm::tblastx::x_aascan_bf::x_stats() {
        COUNTS[0].fetch_add(1, Ordering::Relaxed);
        COUNTS[1].fetch_add(calls, Ordering::Relaxed);
        if x_scan_byte() == (XScanByte::On { avx2: true }) && x_chain_run() {
            COUNTS[2].fetch_add(calls, Ordering::Relaxed);
        }
        if x_scan_byte() == (XScanByte::On { avx2: true }) && x_list_step() {
            COUNTS[3].fetch_add(calls, Ordering::Relaxed);
        }
        if x_list_offsets(x_scan_byte()) {
            COUNTS[4].fetch_add(calls, Ordering::Relaxed);
        }
    }
}

/// The `[X_STATS] TBNSCANBYTE` line (printed by `main` at exit) with `LOSAT_X_STATS`, when the unit
/// path scanned any unit this way (the counters count only with `LOSAT_X_STATS`; the test here is
/// the one `utils/xexit.rs` asks of every report).
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    if !crate::algorithm::tblastx::x_aascan_bf::x_stats() {
        return;
    }
    let [units, calls, runs, steps, holds] = COUNTS.each_ref().map(|c| c.load(Ordering::Relaxed));
    let mode = x_scan_byte_if_read();
    if units > 0 {
        let avx2 = matches!(mode, Some(XScanByte::On { avx2: true }));
        crate::report::ostream::diag_line!(
            "[X_STATS] TBNSCANBYTE units={units} calls={calls} avx2={avx2} runs={runs} \
             steps={steps} holds={holds}"
        );
    }
}

/// The mode if a search read it (the summary must not read the switch for programs that never
/// scanned).
fn x_scan_byte_if_read() -> Option<XScanByte> {
    (COUNTS[0].load(Ordering::Relaxed) > 0).then(x_scan_byte)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (cited at `scan`).
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): `s_blast_aa_scan_subject_one_range` for a table that `fits`
/// (see the module text). Same arguments, same result, same `s_range`; `presence` is
/// `presence_bytes(mode, lookup)` and `offset_pairs` must hold `array_size + X_SCAN_BYTE_SLACK` entries.
/// Its body, `x_scan_one_range_byte_at`, is not inlined: the switch-off scan of `x_scan_unit` keeps
/// its code. Blastx's direct loop calls it
/// too (LOSAT_X_BXSCANBYTE). The call's held block is made in place, in a variable of its list
/// entry's type (`x_list_offsets`), and is not moved.
#[inline(always)]
pub(crate) fn x_scan_one_range_byte(
    mode: XScanByte,
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    x_scan_one_range_byte_at(
        mode,
        lookup,
        presence,
        subject,
        offset_pairs,
        array_size,
        s_range,
        XNoBase,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (cited at `scan`).
/// `x_scan_one_range_byte` with `base` added to every subject offset it writes (`XScanBase`; the
/// scans of TBLASTX's unit path, `x_scan_bf.rs` `x_scan_subject_byte`).
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(crate) fn x_scan_one_range_byte_at<B: XScanBase>(
    mode: XScanByte,
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    let table = XByteTable::new(lookup, presence);
    let mut positions;
    let mut offsets;
    let held = &mut if x_list_offsets(mode) {
        offsets = XScanHeldOf::<XOff>::new(table);
        XScanHeldRef::Offsets(&mut offsets)
    } else {
        positions = XScanHeldOf::<u16>::new(table);
        XScanHeldRef::Positions(&mut positions)
    };
    x_scan_one_range_held_at(mode, subject, offset_pairs, array_size, s_range, held, base)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (cited at `scan`).
/// EXPERIMENT (LOSAT_X_TBNSCANRESUME): `x_scan_one_range_byte` on the table and presence bytes of
/// `held` that keeps in `held` the block of a call that stops on a full offset array, and copies
/// the rest of it when the next call is that call's resumption (the same subject and
/// `s_range[2]`, `s_range[1]` the word that did not fit). Same result and `s_range` as NCBI's
/// scan. A new `held` holds nothing. The list entry of `held` (LOSAT_X_COPYHOLD, chosen when its
/// block was made: `x_list_offsets`) chooses the code of the call, `scan::<u16>` or
/// `scan::<XOff>`; both give the same values with every form (a `held` made for the AVX2 forms and
/// scanned with the plain loops runs their code on its subject offsets).
#[inline(always)]
pub(crate) fn x_scan_one_range_held(
    mode: XScanByte,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    held: &mut XScanHeldRef<'_, '_>,
) -> i32 {
    x_scan_one_range_held_at(
        mode,
        subject,
        offset_pairs,
        array_size,
        s_range,
        held,
        XNoBase,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (cited at `scan`).
/// `x_scan_one_range_held` with `base` added to every subject offset it writes (`XScanBase`). A held
/// block's list names its words with the base of the call that listed them, so a `held` that goes
/// from call to call is scanned with one base (`XNoBase`; `x_scan_one_range_byte_at` makes a new
/// one for each call).
#[inline(never)]
fn x_scan_one_range_held_at<B: XScanBase>(
    mode: XScanByte,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    held: &mut XScanHeldRef<'_, '_>,
    base: B,
) -> i32 {
    let avx2 = mode == XScanByte::On { avx2: true };
    match (mode, held) {
        (XScanByte::Off, _) => unreachable!("x_scan_one_range_byte with the switch off"),
        (_, XScanHeldRef::Positions(held)) => scan::<u16, B>(
            avx2,
            x_chain_run(),
            x_list_step(),
            subject,
            offset_pairs,
            array_size,
            s_range,
            held,
            base,
        ),
        (_, XScanHeldRef::Offsets(held)) => scan::<XOff, B>(
            avx2,
            x_chain_run(),
            x_list_step(),
            subject,
            offset_pairs,
            array_size,
            s_range,
            held,
            base,
        ),
    }
}

// No NCBI counterpart: LOSAT's check that presence bytes belong to the table scanned; NCBI's
// presence vector is part of its table.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): a table that `fits` and presence bytes made from a table of
/// at most its backbone length, checked once (`new`, the only way to make one): every byte of 1
/// is then the index of a cell of this table's backbone (`build_presence`), so `scan` reads the
/// cell of a candidate unchecked. An `XScanHeldOf` keeps one for its life (`XScanHeldOf::new`), so
/// the candidates of a held block are always those of the table and bytes it scans. It keeps the
/// bytes themselves, so a scan reads their address once (`scan`), not through the `XPresence`
/// in every block.
#[derive(Clone, Copy)]
pub(crate) struct XByteTable<'a> {
    lookup: &'a BlastAaLookupTable,
    presence: &'a [u8; X_MASK + 1],
}

impl<'a> XByteTable<'a> {
    /// `lookup` and `presence`, after the checks (a broken pair is a LOSAT bug: the scan stops
    /// before any read).
    #[inline(always)]
    pub(crate) fn new(lookup: &'a BlastAaLookupTable, presence: &'a XPresence) -> Self {
        assert!(
            fits(lookup),
            "LOSAT_X_TBNSCANBYTE: table of word size {}",
            lookup.word_length
        );
        // The presence bytes are 0 from the backbone length of the table they were made from, so
        // every candidate's cell is in this table's backbone.
        assert!(
            presence.cells <= lookup.backbone.len(),
            "LOSAT_X_TBNSCANBYTE: presence bytes of a table of {} cells for a table of {}",
            presence.cells,
            lookup.backbone.len()
        );
        XByteTable {
            lookup,
            presence: &presence.bytes,
        }
    }
}

/// EXPERIMENT (LOSAT_X_TBNSCANRESUME): the table and presence bytes a scan reads (`XByteTable`,
/// fixed for the life of this one), and the block of the scan call that stopped on a full offset
/// array, for its resumption (`x_scan_one_range_held`): the indexes and candidates of the block,
/// the first candidate not copied, and the call that resumes it. Its indexes and candidates are
/// scratch that the candidate stage writes before any read (a block's words, its first `n`
/// candidates), so a new one leaves them unwritten: the scan of `x_scan_one_range_byte`, which
/// makes one per call, writes no 512 bytes of zeros first. `repr(C)` keeps the indexes at its
/// address (the table last), so the scan's block loop has one pointer for both. `T` is the list
/// entry (`XCand`: `u16`, or `XOff` with LOSAT_X_COPYHOLD).
#[repr(C)]
pub(crate) struct XScanHeldOf<'a, T> {
    /// The index of each word of the block (`index[k]` for word `k`), written for its words.
    index: [MaybeUninit<u16>; X_BLOCK],
    cand: [MaybeUninit<T>; X_BLOCK],
    /// The block's candidates (`cand[..n]`); a block is held while `next < n`.
    n: usize,
    /// The first candidate not copied.
    next: usize,
    /// The subject offset of the block's first word.
    block_first: usize,
    /// The resuming call: the subject's address and length, `s_range[1]` and `s_range[2]`
    /// (`held_at`).
    at: (usize, usize, i32, i32),
    /// The table and presence bytes of every call with this one.
    table: XByteTable<'a>,
}

/// EXPERIMENT (LOSAT_X_COPYHOLD): a held block of a scan (`XScanHeldOf`), by reference, with its
/// list entry: the words' positions (`u16`), or their subject offsets (`XOff`) for the AVX2 forms
/// with LOSAT_X_COPYHOLD on (`x_list_offsets`; module text). Each is scanned by code of its own
/// (`x_scan_one_range_held`). The caller owns the block, a variable of its entry's type made in
/// place (`XScanHeldOf::new`), so choosing the entry moves no block (an enum of the blocks
/// themselves was made in a temporary and copied where it was kept: 1,568 bytes per tblastn unit,
/// a cost on `-db` searches of many short subjects).
pub(crate) enum XScanHeldRef<'h, 'a> {
    /// The list of the plain loops, and of the AVX2 forms with `LOSAT_X_COPYHOLD=0`.
    Positions(&'h mut XScanHeldOf<'a, u16>),
    /// The list of the AVX2 forms with LOSAT_X_COPYHOLD (the copy of `copy_block_hold`).
    Offsets(&'h mut XScanHeldOf<'a, XOff>),
}

// No NCBI counterpart: chooses LOSAT's list entry; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_COPYHOLD): whether the held blocks of the scans of `mode` list subject
/// offsets (`XScanHeldOf<XOff>`): `mode` takes the AVX2 forms and LOSAT_X_COPYHOLD is on. Else
/// they list positions (`XScanHeldOf<u16>`).
#[inline(always)]
pub(crate) fn x_list_offsets(mode: XScanByte) -> bool {
    mode == (XScanByte::On { avx2: true }) && x_copy_hold()
}

impl<'a, T: Copy> XScanHeldOf<'a, T> {
    /// One that holds nothing, for the scans of `table`. Inlined, so that a variable made with it
    /// is written in place (its arrays are left unwritten).
    #[inline(always)]
    pub(crate) fn new(table: XByteTable<'a>) -> Self {
        XScanHeldOf {
            index: [MaybeUninit::uninit(); X_BLOCK],
            cand: [MaybeUninit::uninit(); X_BLOCK],
            n: 0,
            next: 0,
            block_first: 0,
            at: (0, 0, 0, 0),
            table,
        }
    }
}

// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANRESUME): whether the unit path's scan on presence bytes resumes a
/// stopped call in its block (`x_scan_one_range_held`) and takes NCBI's offset-array size
/// (`x_scan_unit`). In the strict set: on unless `LOSAT_X_TBNSCANRESUME=0`; read once.
pub(crate) fn x_scan_resume() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNSCANRESUME"))
}

// No NCBI counterpart: reads LOSAT_X_CHAINRUN once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_CHAINRUN): whether the AVX2 copy writes a chain as one run of
/// `X_CHAIN_RUN` pairs (module text). A switch of the strict set, on unless it is `0`.
fn x_chain_run() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_CHAINRUN"))
}

// No NCBI counterpart: reads LOSAT_X_LISTSTEP once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_LISTSTEP): whether the AVX2 candidate stage lists by masks (`list_mask`,
/// module text). A switch of the strict set, on unless it is `0`.
fn x_list_step() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_LISTSTEP"))
}

// No NCBI counterpart: reads LOSAT_X_COPYHOLD once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_COPYHOLD): whether the AVX2 forms list subject offsets and copy on pointers
/// held through the block (`copy_block_hold`, module text). A switch of the strict set, on unless
/// it is `0`.
fn x_copy_hold() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_COPYHOLD"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-127
/// The scan of one call (module text), with the AVX2 forms when `avx2` (and their chain runs when
/// `run`, LOSAT_X_CHAINRUN; their list by masks when `step`, LOSAT_X_LISTSTEP) on the table and
/// presence bytes of `held` (`XByteTable`); the block where it stops is kept in `held`, and
/// copied on from there when this call resumes it. `T` is the list entry (`XCand`;
/// LOSAT_X_COPYHOLD). `base` is added once a block to the subject offset of its first word, from
/// which both stages name the block's words, so no candidate and no hit pays for it.
#[allow(clippy::too_many_arguments)]
fn scan<T: XCand, B: XScanBase>(
    avx2: bool,
    run: bool,
    step: bool,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    held: &mut XScanHeldOf<'_, T>,
    base: B,
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }
    assert!(
        array_size >= 0 && offset_pairs.len() >= array_size as usize + X_SCAN_BYTE_SLACK,
        "offset array of {} entries for array_size {array_size}",
        offset_pairs.len()
    );
    #[cfg(target_arch = "x86_64")]
    debug_assert!(
        !avx2 || avx2_detected(),
        "AVX2 forms without AVX2 and POPCNT"
    );
    // NCBI's loop reads `subject[s + 2]` for every `s <= s_last`. The callers keep every word in
    // `subject`: TBLASTN's `x_scan_unit` does not scan a raised first-range word past it
    // (aa_ungapped.c:499-500), and BLASTX pads its subject (`x_scan_bytes`). The check is that
    // of every amino-acid scan (word size 3: `XByteTable::new` checked that the table `fits`).
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), 3, s_range);
    // The table and presence bytes of every call with `held`, checked once (`XByteTable::new`).
    let XByteTable { lookup, presence } = held.table;
    let table = Table {
        backbone: lookup.backbone.as_ptr(),
        overflow: lookup.overflow.as_ptr(),
        overflow_len: lookup.overflow.len(),
    };
    let dest = offset_pairs.as_mut_ptr();
    let mut totalhits: i32 = 0;
    let mut block_first = s_first;
    // The held block, from its first candidate not copied, when this call resumes the one that
    // stopped in it (its first candidate is the word at `s_range[1]`): the same subject and
    // range. Its candidates were listed from the presence bytes of `held`, those of this call.
    // The key is formed only when a block is held, and when one stops (`held_at`).
    let mut first = 0;
    if held.next < held.n && held.at == held_at(subject, s_range) {
        first = held.next;
        block_first = held.block_first;
    }
    while block_first <= s_last {
        let block_last = s_last.min(block_first + X_BLOCK - 1);
        // The block's first word as the list and the pairs name it.
        let block_named = block_first + base.get() as usize;
        if first == 0 {
            let letters = &subject[block_first..block_last + 3];
            held.n = candidates_any(
                avx2,
                step,
                letters,
                presence,
                &mut held.index,
                &mut held.cand,
                block_named,
            );
        }
        // SAFETY: every candidate copied is an index whose byte is 1 in `presence`, the presence
        // bytes of `held` (listed here, or by the call this one resumes, which scanned the same
        // `held`); the candidate stage of its block (this call's, or the resumed call's) wrote
        // `held.cand[..held.n]` and the indexes of the block's words. Presence bytes are 1 only
        // below the backbone length of the table they were made from (`build_presence`),
        // `cells`, at most this table's (`XByteTable::new`), so every candidate's cell is inside
        // the backbone; `dest` has `array_size + X_SCAN_BYTE_SLACK` entries; AVX2 only when the
        // caller detected it.
        let (total, stop) = unsafe {
            copy_any(
                avx2,
                run,
                &table,
                dest,
                held,
                first,
                block_named,
                totalhits,
                array_size,
            )
        };
        if let Some(s_off) = stop {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
            s_range[1] = (s_off - base.get()) as i32;
            // The word's place among the block's candidates (which ascend), for the next call.
            // SAFETY: `cand[..n]` was written by the candidate stage.
            let cand = unsafe { &*(&held.cand[..held.n] as *const [MaybeUninit<T>] as *const [T]) };
            held.next =
                cand.partition_point(|&c| c.word(block_named) < s_off as usize - block_named);
            held.block_first = block_first;
            held.at = held_at(subject, s_range);
            return total;
        }
        totalhits = total;
        first = 0;
        block_first = block_last + 1;
    }
    held.n = 0;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:125-127
    s_range[1] = (s_last + 1) as i32;
    totalhits
}

// No NCBI counterpart: the key of LOSAT's resumption (`XScanHeldOf::at`).
/// The call that a block held by `scan` resumes in: the subject's address and length,
/// `s_range[1]` and `s_range[2]` (the table and presence bytes are those of the `XScanHeldOf`).
#[inline(always)]
fn held_at(subject: &[u8], s_range: &[i32; 3]) -> (usize, usize, i32, i32) {
    (
        subject.as_ptr() as usize,
        subject.len(),
        s_range[1],
        s_range[2],
    )
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107,121-127,55-57
// (cited at `candidates`).
/// The candidate stage of a block (`candidates`, or `candidates_avx2` when `avx2`, listing by
/// masks when `step` too). The list form is chosen here, once per block and before the stage, so
/// each form is code of its own (`candidates_avx2::<T, true>`, `candidates_avx2::<T, false>`). `T`
/// is the list entry of the block that starts at `block_first` (`XCand`; LOSAT_X_COPYHOLD).
#[inline(always)]
fn candidates_any<T: XCand>(
    avx2: bool,
    step: bool,
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    #[cfg(target_arch = "x86_64")]
    if avx2 {
        // SAFETY: AVX2 and POPCNT only when the caller detected them (`avx2_detected`); every
        // presence byte is 0 or 1 (as at `candidates`' call of `list`).
        return unsafe {
            if step {
                candidates_avx2::<T, true>(letters, presence, index, cand, block_first)
            } else {
                candidates_avx2::<T, false>(letters, presence, index, cand, block_first)
            }
        };
    }
    let _ = (avx2, step);
    candidates(letters, presence, index, cand, block_first)
}

/// The copy stage of `held`'s block from its candidate `first` (`copy`, or `copy_avx2` when
/// `avx2`, `copy_avx2_run` when `run` too; for a list of subject offsets the copies that hold their
/// pointers, `copy_hold_avx2` and `copy_hold_avx2_run`: `XCand::copy_avx2_of`, LOSAT_X_COPYHOLD).
///
/// # Safety
/// As `copy_block`; AVX2 must be there when `avx2`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_any<T: XCand>(
    avx2: bool,
    run: bool,
    table: &Table,
    dest: *mut BlastOffsetPair,
    held: &XScanHeldOf<'_, T>,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    #[cfg(target_arch = "x86_64")]
    if avx2 && run {
        return T::copy_avx2_of::<true>(
            table,
            dest,
            &held.index,
            &held.cand,
            held.n,
            first,
            block_first,
            totalhits,
            array_size,
        );
    }
    #[cfg(target_arch = "x86_64")]
    if avx2 {
        return T::copy_avx2_of::<false>(
            table,
            dest,
            &held.index,
            &held.cand,
            held.n,
            first,
            block_first,
            totalhits,
            array_size,
        );
    }
    let _ = (avx2, run);
    copy(
        table,
        dest,
        &held.index,
        &held.cand,
        held.n,
        first,
        block_first,
        totalhits,
        array_size,
    )
}

/// The lookup table's backbone and overflow, for the copy stage.
struct Table {
    backbone: *const BackboneCell,
    overflow: *const i32,
    overflow_len: usize,
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107,121-127,55-57
/// The plain-loop candidate stage: writes the index of every word of the block (word `k` has the
/// letters `letters[k..k + 3]`; `letters` holds the block's words and two letters more) to `index`
/// and lists the positions (from the block's first word) of the words whose presence byte is 1;
/// returns how many. With `XOff` entries (`T`) the list holds the words' subject offsets (of the
/// block that starts at `block_first`).
#[inline(never)]
fn candidates<T: XCand>(
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    let words = letters.len() - 2;
    let index = &mut index[..words];
    let (a, b, c) = (
        &letters[..words],
        &letters[1..words + 1],
        &letters[2..words + 2],
    );
    // The mask is read once per call: as a constant, the vectorized loop's mask vector is built
    // again at every use by V8 (the Wasm build), three instructions in each 8 words. This is a
    // code-generation hint for V8 (`black_box` returns its argument), to check again when the
    // toolchain or Node changes; the indexes do not depend on it.
    let mask = std::hint::black_box(X_MASK as u16);
    for k in 0..words {
        index[k].write(((a[k] as u16) << 10 | (b[k] as u16) << 5 | c[k] as u16) & mask);
    }
    #[cfg(target_arch = "aarch64")]
    if probe() & 3 != 0 && size_of::<T>() == 2 {
        let cand = unsafe { &mut *(cand as *mut _ as *mut [MaybeUninit<u16>; X_BLOCK]) };
        return if probe() & 1 != 0 {
            unsafe { list_mask_arm::<false>(written(index), presence, cand) }
        } else {
            unsafe { list_mask_arm::<true>(written(index), presence, cand) }
        };
    }
    // SAFETY: every entry of `index` was written above, masked with `mask`, which is `X_MASK`.
    // Every presence byte is 0 or 1: the scan's presence bytes are an `XPresence`'s (`XByteTable`,
    // made only by `XByteTable::new`), and the unit tests check theirs (`run_candidates`).
    unsafe { list(written(index), presence, cand, block_first) }
}

// No NCBI counterpart: a view of LOSAT's scratch (`XScanHeldOf`); it computes nothing.
/// The indexes `index`, written by a candidate stage, as values.
///
/// # Safety
/// Every entry of `index` is written.
#[inline(always)]
unsafe fn written(index: &[MaybeUninit<u16>]) -> &[u16] {
    // SAFETY: (caller) every entry is written, and `MaybeUninit<u16>` has the layout of `u16`.
    unsafe { &*(index as *const [MaybeUninit<u16>] as *const [u16]) }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83,90
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
/// NCBI's `PV_TEST` of every word of a block, without a branch: the positions of the words of
/// `index` whose presence byte is 1, in `cand`, and how many. Each word's position is written at
/// the next free entry, which moves on by the word's presence byte (one add per word; the Wasm
/// build has no scaled addressing to form the entry from a count). The entry is the list's `T`
/// (`XCand::of`: the word's position, or as an `XOff` its subject offset in the block that starts
/// at `block_first`).
///
/// # Safety
/// Every index of `index` is at most `X_MASK` (both candidate stages write them masked), and
/// every byte of `presence` is 0 or 1 (the bytes of an `XPresence`, made only by `build_presence`).
#[inline(always)]
unsafe fn list<T: XCand>(
    index: &[u16],
    presence: &[u8; X_MASK + 1],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    let start = cand.as_mut_ptr().cast::<T>();
    let mut out = start;
    for (k, &ix) in index.iter().enumerate() {
        debug_assert!(ix as usize <= X_MASK);
        // SAFETY: (caller) `ix <= X_MASK`, the last index of `presence` (its type has
        // `X_MASK + 1` bytes).
        let bit = unsafe { *presence.get_unchecked(ix as usize) } as usize;
        // SAFETY: (caller) every presence byte is 0 or 1, so `out` is `start + n` with
        // `n <= k < index.len() <= X_BLOCK` (`n` = the candidates before word `k`), inside `cand`.
        unsafe {
            out.write(T::of(k, block_first));
            out = out.add(bit);
        }
    }
    // SAFETY: `out` was moved on from `start` inside `cand`, never back.
    unsafe { out.offset_from_unsigned(start) }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107,121-127,55-57
// (cited at `candidates`)
/// The AVX2 candidate stage: `candidates` with the indexes made 16 at a time (three shifted loads
/// of 16 letters each), listed by masks when `MASK` (`list_mask`, LOSAT_X_LISTSTEP), else by
/// `list`; the same values. One function per list form (`candidates_any` chooses once per block),
/// so neither form's loop holds the other's code. `T` is the list entry of the block that starts
/// at `block_first` (`XCand`; LOSAT_X_COPYHOLD).
///
/// # Safety
/// AVX2 and POPCNT must be there (`avx2_detected`), and every byte of `presence` is 0 or 1 (as
/// `list`).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
#[inline(never)]
unsafe fn candidates_avx2<T: XCand, const MASK: bool>(
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    use std::arch::x86_64::*;
    let words = letters.len() - 2;
    let l = letters.as_ptr();
    let ixp = index.as_mut_ptr().cast::<u16>();
    let mask = _mm256_set1_epi16(X_MASK as i16);
    let mut k = 0usize;
    // Words k .. k + 16 read the letters k .. k + 18 (the last load ends at k + 18).
    while k + 16 <= words {
        let a = _mm256_cvtepu8_epi16(_mm_loadu_si128(l.add(k) as *const __m128i));
        let b = _mm256_cvtepu8_epi16(_mm_loadu_si128(l.add(k + 1) as *const __m128i));
        let c = _mm256_cvtepu8_epi16(_mm_loadu_si128(l.add(k + 2) as *const __m128i));
        let v = _mm256_or_si256(
            _mm256_or_si256(_mm256_slli_epi16::<10>(a), _mm256_slli_epi16::<5>(b)),
            c,
        );
        _mm256_storeu_si256(ixp.add(k) as *mut __m256i, _mm256_and_si256(v, mask));
        k += 16;
    }
    while k < words {
        let v = (*l.add(k) as u16) << 10 | (*l.add(k + 1) as u16) << 5 | *l.add(k + 2) as u16;
        *ixp.add(k) = v & X_MASK as u16;
        k += 1;
    }
    // SAFETY: the indexes of the block's `words` words were written above, each masked with
    // `X_MASK` (the vector loop's `mask`, the tail's `&`); every presence byte is 0 or 1, and AVX2
    // and POPCNT are there (caller).
    let index = written(&index[..words]);
    if MASK {
        return list_mask(index, presence, cand, block_first);
    }
    list(index, presence, cand, block_first)
}

// No NCBI counterpart: how many words `list_mask` takes at a time; NCBI tests one word at a time.
/// EXPERIMENT (LOSAT_X_LISTSTEP): the words a step of `list_mask` (the bits of a step's mask, the
/// bytes of a row of `X_MASK_POS`; the block lister of `lookup::x_clut_scan` asserts it is 8).
pub(crate) const X_LIST_STEP: usize = 8;

// No NCBI counterpart: a code-generation hint (no instruction); it changes no value.
/// `entry`, with how it was computed hidden from the compiler (an empty `asm!`), so that the add
/// that made it stays an add and is not folded into the next store's address (module text).
#[cfg(target_arch = "x86_64")]
#[inline(always)]
// The block reads and writes no memory: the pointer only passes through a register (`nomem` holds).
#[allow(clippy::pointers_in_nomem_asm_block)]
fn opaque_entry<P>(mut entry: *mut P) -> *mut P {
    // SAFETY: no instruction (an assembler comment that names the register): the register keeps
    // the pointer; no memory, stack or flags are touched.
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
/// `opaque_entry`), so that `list_mask`'s mask is made as two sums of four bytes (three `lea`
/// each) and one shift and add, not regrouped into eight shifted terms.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
fn opaque_bits(mut bits: usize) -> usize {
    // SAFETY: no instruction (an assembler comment that names the register); no memory, stack or
    // flags are touched.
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
/// entries `k + X_MASK_POS[mask][j]` of the step of word `k` written in one store at the entry
/// pointer (`put_lanes16`), and the pointer moved on by the mask's population count through
/// `opaque_entry`; the words after the last whole step one by one, as `list`. The same candidates
/// in the same order: a step's entries past its set bits are written too, but the next step (or
/// word) writes from the first of them, and those the last write leaves lie at and after the count
/// returned, which bounds every read of `cand` (`cand[..n]`). The entries are the list's `T`
/// (`XCand`: the step's lanes and store; as `XOff`s the words' subject offsets in the block that
/// starts at `block_first`, eight in one 32-byte store).
///
/// # Safety
/// As `list`: every index of `index` is at most `X_MASK` and every byte of `presence` is 0 or 1.
/// AVX2 and POPCNT must be there.
#[cfg(target_arch = "x86_64")]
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
        // inside `cand`. AVX2 and POPCNT (caller).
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
            out = opaque_entry(out.add(mask.count_ones() as usize));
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

// No NCBI counterpart: writes list entries; the candidates and their order are NCBI's.
/// `list_mask`'s store of a step: the eight entries `lanes + at[j]` (`at[j]` widened to 16 bits)
/// in one 16-byte store at `out`.
///
/// # Safety
/// `out` has eight entries to write; `at` is a row of `X_MASK_POS`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn put_lanes16(
    out: *mut u16,
    lanes: std::arch::x86_64::__m128i,
    at: *const [u8; X_LIST_STEP],
) {
    use std::arch::x86_64::*;
    let positions = _mm_cvtepu8_epi16(_mm_loadl_epi64(at as *const __m128i));
    _mm_storeu_si128(out as *mut __m128i, _mm_add_epi16(lanes, positions));
}

// No NCBI counterpart: list entries of a step; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_COPYHOLD): `XCand::lanes` of `XOff`, the subject offset `first` in every
/// lane.
///
/// # Safety
/// AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn lanes32(first: u32) -> std::arch::x86_64::__m256i {
    std::arch::x86_64::_mm256_set1_epi32(first as i32)
}

// No NCBI counterpart: list entries of a step; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_COPYHOLD): `XCand::lanes_on` of `XOff` (`X_LIST_STEP` more in every lane).
///
/// # Safety
/// AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn lanes32_on(lanes: std::arch::x86_64::__m256i) -> std::arch::x86_64::__m256i {
    use std::arch::x86_64::*;
    _mm256_add_epi32(lanes, _mm256_set1_epi32(X_LIST_STEP as i32))
}

// No NCBI counterpart: writes list entries; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_COPYHOLD): `XCand::put_lanes` of `XOff`: the eight entries `lanes + at[j]`
/// (`at[j]` widened to 32 bits) in one 32-byte store at `out`.
///
/// # Safety
/// As `put_lanes16`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn put_lanes32(
    out: *mut u32,
    lanes: std::arch::x86_64::__m256i,
    at: *const [u8; X_LIST_STEP],
) {
    use std::arch::x86_64::*;
    let positions = _mm256_cvtepu8_epi32(_mm_loadl_epi64(at as *const __m128i));
    _mm256_storeu_si256(out as *mut __m256i, _mm256_add_epi32(lanes, positions));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,100
/// Whether three hits for each of the `left` candidates fit after `totalhits` (then no candidate
/// of up to `AA_HITS_PER_CELL` hits can stop the scan): NCBI's test of the copy stage made once
/// for the cells of up to `AA_HITS_PER_CELL` hits that follow. `0 <= totalhits <= array_size` (a
/// cell is written only after NCBI's test or under this room) and `left <= X_BLOCK`, so the sum is
/// exact in `usize` on every target (in the Wasm build's 32 bits too, which a 64-bit sum turned
/// into 64-bit loop counters).
#[inline(always)]
fn room_for_rest(totalhits: i32, left: usize, array_size: i32) -> bool {
    debug_assert!(0 <= totalhits && totalhits <= array_size && left <= X_BLOCK);
    totalhits as usize + AA_HITS_PER_CELL * left <= array_size as usize
}

/// The plain-loop copy stage for the candidates `cand[..n]` of the block that starts at
/// `block_first` (`copy_block`).
///
/// # Safety
/// As `copy_block`.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy<T: XCand>(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<T>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block::<T, false, false>(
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

/// The AVX2 copy stage (`copy_block` with the AVX2 writes).
///
/// # Safety
/// As `copy`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_avx2(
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

/// The AVX2 copy stage with the chain runs (`copy_block` with `write_avx2`'s runs,
/// LOSAT_X_CHAINRUN).
///
/// # Safety
/// As `copy`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_avx2_run(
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:91-123
/// The copy stage for the candidates `cand[first..n]` of the block that starts at `block_first`
/// (NCBI's statements above, in NCBI's order): the new total, and the subject offset of the word
/// at which the offset array has no room, if one has none. While three hits for every candidate
/// left fit, a cell of up to `AA_HITS_PER_CELL` hits is written without NCBI's test (after it they
/// still fit); a larger cell takes the test, and the room is computed again after it. A candidate
/// met without that room takes the test whatever its size. `AVX2` = the AVX2 writes (`write`),
/// `RUN` their chain runs (LOSAT_X_CHAINRUN). `T` is the list entry (`XCand`; with the AVX2 writes
/// `u16`: a list of `XOff` takes `copy_block_hold`, LOSAT_X_COPYHOLD).
///
/// # Safety
/// `cand[..n]` and the indexes of the words they name are written (the candidate stage), and
/// those indexes are those of backbone cells of `table`; `dest` has `array_size +
/// X_SCAN_BYTE_SLACK` entries; AVX2 must be there when `AVX2`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_block<T: XCand, const AVX2: bool, const RUN: bool>(
    table: &Table,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<T>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    mut totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    let cand = cand.as_ptr().cast::<T>();
    let index = index.as_ptr().cast::<u16>();
    let mut i = first;
    'block: while i < n {
        if room_for_rest(totalhits, n - i, array_size) {
            // The cells of up to `AA_HITS_PER_CELL` hits, up to the next larger cell (`i < n`
            // here). The larger cell leaves the loop with its position, cell and hit count, and
            // its test and copy are after the loop: its values (the overflow array, the array
            // size) are not kept through the loop (the Wasm build kept them in stack slots and
            // reloaded the subject offset from one for every candidate), and its copy does not
            // test the hit count again.
            let (e, cell, numhits) = loop {
                let e = *cand.add(i);
                let cell = table.backbone.add(*index.add(e.word(block_first)) as usize);
                let numhits = (*cell).num_used;
                if numhits as usize > AA_HITS_PER_CELL {
                    break (e, cell, numhits);
                }
                write_cell::<AVX2>(dest.add(totalhits as usize), cell, e.s_off(block_first));
                totalhits += numhits;
                i += 1;
                if i == n {
                    break 'block;
                }
            };
            let s_off = e.s_off(block_first);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
            if numhits > array_size - totalhits {
                return (totalhits, Some(s_off));
            }
            let d = dest.add(totalhits as usize);
            write_chain::<AVX2, RUN>(table, d, cell, numhits as usize, s_off);
            totalhits += numhits;
        } else {
            let e = *cand.add(i);
            let cell = table.backbone.add(*index.add(e.word(block_first)) as usize);
            let numhits = (*cell).num_used;
            let s_off = e.s_off(block_first);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
            // (cited above)
            if numhits > array_size - totalhits {
                return (totalhits, Some(s_off));
            }
            let d = dest.add(totalhits as usize);
            write::<AVX2, RUN>(table, d, cell, numhits as usize, s_off);
            totalhits += numhits;
        }
        i += 1;
    }
    (totalhits, None)
}

/// EXPERIMENT (LOSAT_X_COPYHOLD): the AVX2 copy stage of a list of subject offsets that holds its
/// pointers through the block (`copy_block_hold`).
///
/// # Safety
/// As `copy`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_hold_avx2(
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

/// EXPERIMENT (LOSAT_X_COPYHOLD): `copy_hold_avx2` with the chain runs (LOSAT_X_CHAINRUN).
///
/// # Safety
/// As `copy`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
#[inline(never)]
unsafe fn copy_hold_avx2_run(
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
#[cfg(target_arch = "x86_64")]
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
/// EXPERIMENT (LOSAT_X_COPYHOLD): `copy_block` with the AVX2 writes for a list of subject offsets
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
/// As `copy_block` with `AVX2`.
#[cfg(target_arch = "x86_64")]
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
/// EXPERIMENT (LOSAT_X_COPYHOLD): `write_cell_avx2` with the subject offset broadcast from its list
/// entry `at` (one `vpbroadcastd` from memory: no move from a general register and no shuffle; an
/// `asm!` line, because the compiler takes the offset loaded for the index and broadcasts the
/// register), then the same store (`write_cell_lanes`).
///
/// # Safety
/// As `write_cell`; `at` points at the word's list entry; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn write_cell_hold(d: *mut BlastOffsetPair, cell: *const BackboneCell, at: *const u32) {
    use std::arch::x86_64::__m256i;
    let s: __m256i;
    // SAFETY: (caller) `at` is the address of an initialized entry; the instruction reads its
    // four bytes and nothing else, and touches no stack or flags.
    std::arch::asm!(
        "vpbroadcastd {s}, dword ptr [{at}]",
        s = out(ymm_reg) s,
        at = in(reg) at,
        options(pure, readonly, nostack, preserves_flags),
    );
    write_cell_lanes(d, cell, s);
}

/// One offset pair as the 8 bytes it is in memory (`q_off`, then `s_off`: `BlastOffsetPair` is
/// `repr(C)`), to write it with one store.
#[inline(always)]
fn pair_bits(q_off: u32, s_off: u32) -> u64 {
    if cfg!(target_endian = "little") {
        q_off as u64 | (s_off as u64) << 32
    } else {
        (q_off as u64) << 32 | s_off as u64
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-105
/// Writes the `numhits` hits of `cell` (its `num_used`; subject offset `s_off`) at `d`: a cell of
/// up to `AA_HITS_PER_CELL` hits by `write_cell`, a larger one by `write_chain`.
///
/// # Safety
/// As `write_chain` for a larger cell, as `write_cell` for the others.
#[inline(always)]
unsafe fn write<const AVX2: bool, const RUN: bool>(
    table: &Table,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    if numhits <= AA_HITS_PER_CELL {
        write_cell::<AVX2>(d, cell, s_off);
    } else {
        write_chain::<AVX2, RUN>(table, d, cell, numhits, s_off);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114
/// Writes the hits of `cell`, a cell of up to `AA_HITS_PER_CELL` hits (subject offset `s_off`), at
/// `d` as `AA_HITS_PER_CELL` pairs (with AVX2 `AA_HITS_PER_CELL + 1` in one store), of which the
/// first `num_used` are the hits; the others are not part of the result.
///
/// # Safety
/// `cell` is a backbone cell of up to `AA_HITS_PER_CELL` hits; `d` has room for its hits and
/// `X_SCAN_BYTE_SLACK` entries more; AVX2 must be there when `AVX2`.
#[inline(always)]
unsafe fn write_cell<const AVX2: bool>(
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    s_off: u32,
) {
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        return write_cell_avx2(d, cell, s_off);
    }
    #[cfg(target_arch = "aarch64")]
    if probe() & 4 != 0 {
        use std::arch::aarch64::*;
        let c = vld1q_u32(cell.cast::<u32>()); // num_used e0 e1 e2
        let q = vextq_u32::<1>(c, c); // e0 e1 e2 num_used
        let s = vdupq_n_u32(s_off);
        vst1q_u32_x2(
            d.cast::<u32>(),
            uint32x4x2_t(vzip1q_u32(q, s), vzip2q_u32(q, s)),
        );
        return;
    }
    let d = d.cast::<u64>();
    for j in 0..AA_HITS_PER_CELL {
        d.add(j)
            .write_unaligned(pair_bits((*cell).entries[j] as u32, s_off));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:103-105,110-114
/// Writes the `numhits` hits of `cell`, a cell of more than `AA_HITS_PER_CELL` (its `num_used`;
/// subject offset `s_off`), at `d` from the overflow array, four pairs at a time. The pairs past
/// the cell's hits are not part of the result; it writes at most three of them (with `RUN` and
/// AVX2, at most `X_CHAIN_RUN - 4` when it has fewer hits than that), and reads past its query
/// offsets only while they stay inside the overflow array (else its last pairs are written one by
/// one).
///
/// # Safety
/// `cell` is a backbone cell of `table` of `numhits > AA_HITS_PER_CELL` hits; `d` has room for
/// them and `X_SCAN_BYTE_SLACK` entries more; AVX2 must be there when `AVX2`.
#[inline(always)]
unsafe fn write_chain<const AVX2: bool, const RUN: bool>(
    table: &Table,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    debug_assert!(numhits == (*cell).num_used as usize && numhits > AA_HITS_PER_CELL);
    #[cfg(target_arch = "x86_64")]
    if AVX2 {
        return write_chain_avx2::<RUN>(table, d, cell, numhits, s_off);
    }
    #[cfg(target_arch = "aarch64")]
    if probe() & 16 != 0 {
        use std::arch::aarch64::*;
        let cursor = (*cell).cursor();
        let src = table.overflow.add(cursor).cast::<u32>();
        let s = vdupq_n_u32(s_off);
        let d = d.cast::<u32>();
        if cursor + X_CHAIN_RUN <= table.overflow_len {
            let mut j = 0;
            while j < X_CHAIN_RUN {
                let q = vld1q_u32_x2(src.add(j));
                vst2q_u32(d.add(2 * j), uint32x4x2_t(q.0, s));
                vst2q_u32(d.add(2 * j + 8), uint32x4x2_t(q.1, s));
                j += 8;
            }
            while j < numhits {
                if cursor + j + 4 > table.overflow_len {
                    for i in j..numhits {
                        d.cast::<u64>()
                            .add(i)
                            .write_unaligned(pair_bits(*src.add(i), s_off));
                    }
                    break;
                }
                vst2q_u32(d.add(2 * j), uint32x4x2_t(vld1q_u32(src.add(j)), s));
                j += 4;
            }
            return;
        }
    }
    let d = d.cast::<u64>();
    let cursor = (*cell).cursor();
    let src = table.overflow.add(cursor);
    let whole = chain_whole(table, cursor, numhits);
    // SAFETY: the first `whole` query offsets are inside the overflow array (`chain_whole`) and `d`
    // has room for `whole <= numhits + 3` pairs; the two do not overlap.
    chain_fours(
        std::slice::from_raw_parts_mut(d.cast::<u8>(), 8 * whole),
        std::slice::from_raw_parts(src, whole),
        s_off,
    );
    for j in whole..numhits {
        d.add(j)
            .write_unaligned(pair_bits(*src.add(j) as u32, s_off));
    }
}

/// Writes the pairs of the query offsets `src` (a multiple of four) with the subject offset
/// `s_off` to `dst` (8 bytes per pair), four at a time. The two slices are separate arguments so
/// that the compiler knows they do not overlap and can widen the four without a runtime test.
#[inline(always)]
fn chain_fours(dst: &mut [u8], src: &[i32], s_off: u32) {
    for (out, q) in dst.chunks_exact_mut(32).zip(src.chunks_exact(4)) {
        for l in 0..4 {
            out[8 * l..8 * l + 8].copy_from_slice(&pair_bits(q[l] as u32, s_off).to_ne_bytes());
        }
    }
}

/// The pairs of an overflow chain of `numhits` hits at `cursor` written four at a time: all of
/// them, rounded up to four, when those query offsets are inside the overflow array, else the
/// whole fours.
#[inline(always)]
fn chain_whole(table: &Table, cursor: usize, numhits: usize) -> usize {
    if cursor + numhits.next_multiple_of(4) <= table.overflow_len {
        numhits.next_multiple_of(4)
    } else {
        numhits & !3
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114 (cited at
// `write_cell`)
/// `write_cell` with AVX2: one 32-byte store (`[e0, s, e1, s, e2, s, e2, s]` from the cell
/// `[num_used, e0, e1, e2]`; `write_cell_lanes`).
///
/// # Safety
/// As `write_cell`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn write_cell_avx2(d: *mut BlastOffsetPair, cell: *const BackboneCell, s_off: u32) {
    write_cell_lanes(d, cell, std::arch::x86_64::_mm256_set1_epi32(s_off as i32));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114 (cited at
// `write_cell`)
/// The store of `write_cell_avx2` and `write_cell_hold`: the 32 bytes `[e0, s, e1, s, e2, s, e2,
/// s]` from the cell `[num_used, e0, e1, e2]` and `s`, the subject offset in every 32-bit lane.
///
/// # Safety
/// As `write_cell`; AVX2 must be there.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn write_cell_lanes(
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    s: std::arch::x86_64::__m256i,
) {
    use std::arch::x86_64::*;
    const _: () = assert!(std::mem::size_of::<BackboneCell>() == 16 && AA_HITS_PER_CELL == 3);
    const _: () =
        assert!(std::mem::size_of::<BlastOffsetPair>() == 8 && cfg!(target_endian = "little"));
    let order = _mm256_setr_epi32(1, 0, 2, 0, 3, 0, 3, 0);
    let c = _mm256_broadcastsi128_si256(_mm_loadu_si128(cell as *const __m128i));
    let v = _mm256_blend_epi32::<0xAA>(_mm256_permutevar8x32_epi32(c, order), s);
    _mm256_storeu_si256(d as *mut __m256i, v);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:103-105,110-114 (cited at
// `write_chain`)
/// `write_chain` with AVX2: 32-byte stores of four query offsets widened to 64 bits with `s_off`
/// in the high halves. With `RUN` (LOSAT_X_CHAINRUN), a chain that has `X_CHAIN_RUN` query
/// offsets inside the overflow array from its start writes its first `X_CHAIN_RUN` pairs without
/// reading its hit count, and loops only past them.
///
/// # Safety
/// As `write_chain`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn write_chain_avx2<const RUN: bool>(
    table: &Table,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    use std::arch::x86_64::*;
    const _: () =
        assert!(std::mem::size_of::<BlastOffsetPair>() == 8 && cfg!(target_endian = "little"));
    let cursor = (*cell).cursor();
    let src = table.overflow.add(cursor);
    let high = _mm256_set1_epi64x((s_off as i64) << 32);
    let mut j = 0;
    if RUN && cursor + X_CHAIN_RUN <= table.overflow_len {
        // A fixed count: the loop is unrolled and has no branch on `numhits`.
        while j < X_CHAIN_RUN {
            let q = _mm256_cvtepu32_epi64(_mm_loadu_si128(src.add(j) as *const __m128i));
            _mm256_storeu_si256(d.add(j) as *mut __m256i, _mm256_or_si256(q, high));
            j += 4;
        }
        if numhits <= X_CHAIN_RUN {
            return;
        }
    }
    let whole = chain_whole(table, cursor, numhits);
    while j < whole {
        let q = _mm256_cvtepu32_epi64(_mm_loadu_si128(src.add(j) as *const __m128i));
        _mm256_storeu_si256(d.add(j) as *mut __m256i, _mm256_or_si256(q, high));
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

/// PROBE: bits of LOSAT_PROBE_F.
#[inline(always)]
fn probe() -> u32 {
    static F: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
    *F.get_or_init(|| {
        std::env::var("LOSAT_PROBE_F")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    })
}

#[cfg(target_arch = "aarch64")]
static X_MASK_COUNT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = (i as u32).count_ones() as u8;
        i += 1;
    }
    t
};

#[cfg(target_arch = "aarch64")]
#[inline(never)]
unsafe fn list_mask_arm<const CNT: bool>(
    index: &[u16],
    presence: &[u8; X_MASK + 1],
    cand: &mut [MaybeUninit<u16>; X_BLOCK],
) -> usize {
    use std::arch::aarch64::*;
    let start = cand.as_mut_ptr().cast::<u16>();
    let mut out = start;
    let p = presence.as_ptr();
    let at = X_MASK_POS.0.as_ptr();
    let (steps, rest) = index.as_chunks::<X_LIST_STEP>();
    let mut lanes = vdupq_n_u16(0);
    let on = vdupq_n_u16(X_LIST_STEP as u16);
    for w in steps {
        let b = w.map(|ix| *p.add(ix as usize) as usize);
        let low = (b[0] + 2 * b[1]) + 4 * (b[2] + 2 * b[3]);
        let high = (b[4] + 2 * b[5]) + 4 * (b[6] + 2 * b[7]);
        let mask = low + 16 * high;
        vst1q_u16(out, vaddw_u8(lanes, vld1_u8(at.add(mask).cast())));
        out = out.add(if CNT {
            mask.count_ones() as usize
        } else {
            *X_MASK_COUNT.get_unchecked(mask) as usize
        });
        lanes = vaddq_u16(lanes, on);
    }
    let mut k = steps.len() * X_LIST_STEP;
    for &ix in rest {
        let bit = *p.add(ix as usize) as usize;
        out.write(k as u16);
        out = out.add(bit);
        k += 1;
    }
    out.offset_from_unsigned(start)
}

#[cfg(test)]
#[path = "x_scan_byte_tests.rs"]
mod tests;
