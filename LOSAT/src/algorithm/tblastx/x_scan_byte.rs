//! EXPERIMENT (LOSAT_X_TBNSCANBYTE): tblastn's lookup scan with the table indexes of a block of
//! words made at once and their presence read from one byte per index, and the hits of a block
//! copied after them.
//!
//! The module lives in tblastx, the lowest program that scans with it (tblastx's unit-group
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
//! For a table of word size 3 and 5-bit letters (tblastn's, `fits`) the index of the word at `s` is
//! `(subject[s] << 10 | subject[s + 1] << 5 | subject[s + 2]) & 0x7fff`: the rolled index is
//! `((index << 5) | letter) & mask`, and the letters before `s` are shifted past bit 14 and masked
//! away, so both give the same number for any bytes. Here each block's indexes are made from the
//! letters directly, 16 at a time by the vector forms (or by a plain loop), with no chain between
//! words. Its candidates are listed from `presence`, the presence vector with one byte per index (1
//! where `pv` has the bit, 0 elsewhere, 32 KB for the 15-bit index space), so the test is one load
//! instead of a load, a shift and a mask. Indexes past the backbone read 0 and are never
//! candidates.
//!
//! The copy then takes the block's candidates in position order, as NCBI's loop does, each once.
//! While three hits for every candidate left in the block fit in the offset array (one test, made
//! again only after a cell of more hits), the hits of a cell of up to `AA_HITS_PER_CELL` are
//! written without the capacity test, as three pairs of one 8-byte store each (by the vector forms
//! four pairs, 32 bytes: with AVX2 the cell broadcast, one `vpermd`, one `vpblendd` with the
//! subject offset and one store; with NEON one `ext` and two `zip`s with it and two stores; with
//! simd128 two shuffles with it and two stores) of which the first `num_used` count. A cell of more
//! hits, and every candidate met while the block could fill the array, takes NCBI's test; a larger
//! cell's hits are then written four pairs at a time from the overflow array. When a word's hits do
//! not fit, `s_range[1]` is that word's position and the scan returns, so the next call resumes
//! there. The offset pairs and the `s_range` values of every call are NCBI's (the words after the
//! stop were looked at but not used; the next call looks at them again, as with the branch-free
//! scan). By default the vector forms copy so only up to a block's first larger cell
//! (LOSAT_X_COPYTWO, below).
//!
//! EXPERIMENT (LOSAT_X_TBNSCANRESUME): the unit path keeps the block where a call stops (its
//! indexes, its candidates and the word that did not fit, `XScanHeldOf`), and the next call of the
//! same range copies on from that candidate instead of making the block's candidates again
//! (`x_scan_one_range_held`; the copy loop is the one above). A stop then costs a call, not a
//! block of words, and the unit path gives the offset array NCBI's size, 4096 + the longest chain
//! (`search_seed.rs` `x_scan_unit`; `lookup_wrap.c:264-266`; at most the plan's size), instead of
//! 32768 + it (`X_PAIR_ROOM`). The pairs and the `s_range` of every call are still NCBI's.
//!
//! LOSAT_X_COPYTWO: with the vector forms, a block's hits are copied in two steps (`copy_two`). The
//! copy before (`copy_block_hold`) branches, for every candidate, on whether the cell's hits are
//! its own entries or a chain of the overflow array. Where a table has both, as one of a few
//! proteins or more has, which of them comes next is hard to predict, and the chain's end is one
//! more such branch. `copy_two` goes as before up to a block's first chain; from there it writes
//! the four integers of every candidate's cell, which are its pairs if the hits are its own, and
//! lists the chains (every candidate from there on takes NCBI's capacity test), and then writes the
//! listed chains over them, `X_CHAIN_FIXED` hits without a branch on their number. The pairs, their
//! order and `s_range` of every call are those of the copy before (unit tests
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`,
//! `the_copy_stage_equals_ncbis_statements_at_every_exit`); nothing is written past a chain's hits.
//! With the plain loops nothing changes. `LOSAT_X_COPYTWO=0` runs the copy before, which, like the
//! vector copy of a list of positions, writes a chain's first `X_CHAIN_RUN` pairs as one run where
//! the overflow array holds that many from its start, without reading its hit count (until this
//! switch LOSAT_X_CHAINRUN, 2026-11-16).
//!
//! EXPERIMENT (LOSAT_X_LISTSTEP): with the vector forms, the candidate list of a block is written
//! `X_LIST_STEP` words a step by masks (`list_mask`) instead of a word a step (`list`). `list`
//! writes each word's position at the entry pointer and moves the pointer on by the word's presence
//! byte: per word a presence load, a store and a pointer add that the next store's address waits
//! for, a chain of one add per word through the whole block. `list_mask` reads the eight presence
//! bytes of a step and sums them into the step's mask (bit `j` = word `j`), reads the positions of
//! the mask's set bits from a table of 256 rows (`X_MASK_POS`, 2 KiB), writes the step's eight
//! entries (the step's first position plus those positions) at once at the entry pointer (as
//! subject offsets, LOSAT_X_COPYHOLD, one 32-byte store with AVX2, two of 16 bytes elsewhere;
//! as positions one 16-byte store), and moves the pointer on by the count of the mask's set bits:
//! per step the eight presence loads stay (summed into the mask by adds off the pointer's chain),
//! and one table load, that store, one count and one pointer add replace eight stores and eight
//! dependent pointer adds, at any density of candidates. The entries past a step's set bits are
//! written too; they lie inside `cand` (a step's entries end at most at its last word) and are
//! overwritten by the next steps' entries or lie past the block's count, which bounds every read
//! of the list (`n`: the copy stage reads `cand[..n]`). Empty `asm!`s (no instruction;
//! `opaque_entry`, `opaque_bits`) keep every store's address the pointer alone (unrolled, LLVM
//! folds the adds into the next stores' addresses, which the workstation's Ice Lake cores issue as
//! two µops instead of one) and the mask two sums of four bytes (not on WebAssembly, for which
//! stable Rust has no `asm!`). The count takes POPCNT on x86-64,
//! which every CPU with AVX2 has (the vector forms run where the CPU has both, `vector_detected`),
//! `i32.popcnt` on WebAssembly, and a table of the 256 masks' counts on aarch64 (Neoverse-N2 and
//! V3: less time than NEON's `cnt`, which takes the mask to a vector register and back). The
//! candidates and their order are those of `list` (unit tests
//! `list_forms_equal_the_presence_bytes_at_every_density`,
//! `indexes_and_presence_equal_the_rolled_index_and_pv`). The plain loops keep `list`.
//! `LOSAT_X_LISTSTEP=0` takes `list` with the vector forms too. Before the mask form (2026-11-23 to
//! 2026-12) the switch wrote a step's words one store and one pointer add each (`list_steps`); one
//! protein x the human genome (`-db`, one core, ws A/B against dev a46dc6c07b) takes cycles x0.979
//! (instructions x0.951) of that form by masks.
//!
//! EXPERIMENT (LOSAT_X_COPYHOLD): with the vector forms, a block's candidate list holds the words'
//! subject offsets (`XOff`, a `u32`) instead of their positions in the block (`u16`), in both list
//! forms, and the vector copy stage (`copy_block_hold`; by default now `copy_two`, LOSAT_X_COPYTWO,
//! which holds them too) holds its pointers through the whole block:
//! `c` the next candidate's entry and `d` the next pair, with the end of the list and the end of
//! the offset array as pointers set once. NCBI's two tests become pointer differences of the same
//! values (the room of `room_for_rest` is `AA_HITS_PER_CELL * (end - c) <= lim - d`, the test of a
//! cell `numhits > lim - d`: `d - dest` is the total and `end - c` the candidates left), and the
//! total is made from `d` only where the copy returns. A cell of up to `AA_HITS_PER_CELL` hits
//! reads its index through the index array moved back by the block's first offset (`at_s`) and
//! broadcasts its pairs' subject offset from the list entry (`write_cell_hold`); a larger cell (a
//! chain) is tested and written on the same pointers, and the loop goes on from the next candidate
//! with no count made or read. The copy before (`copy_block` with the vector writes) runs its cells
//! of up to `AA_HITS_PER_CELL` hits on counts, makes the pair's address from the total and the
//! subject offset from the block's first offset for every candidate, and computes the room again
//! after each chain; a form that ran the small cells on pointers but turned them back into counts
//! at each chain and made them again after it (probe a8727e2f69) cost 15 instructions a chain (40
//! BUSCO proteins x the yeast genome, `-db`, one core: cycles +2.8 %). One core on the workstation,
//! against the copy before (probe 2fe72f2b18, warm-up + 5 rounds): one protein x the human genome
//! (`-db`) cycles -3.85 %, the 40 BUSCO proteins -0.46 %, the other cases within the copy's spread.
//! The candidates, their order, the pairs and `s_range` of every call, the word where a full offset
//! array stops the call and the resumption of its block are those of the copy before (unit tests
//! `x_scan_byte_equals_ncbi_scan_on_random_subjects`,
//! `the_copy_stage_equals_ncbis_statements_at_every_exit`,
//! `list_forms_equal_the_presence_bytes_at_every_density`, which run both list entries in one
//! build). The plain loops keep the positions and the copy before. `LOSAT_X_COPYHOLD=0` takes the
//! copy before with the vector forms too. The list entry is chosen where a held block is made
//! (`x_list_offsets`): once per unit in the tblastn unit path (`search_seed.rs` `x_scan_unit_of`),
//! once per call of `x_scan_one_range_byte`. The block is made in place, as a variable of its
//! entry's type (`XScanHeldOf<u16>` or `XScanHeldOf<XOff>`), so no held block is moved or copied,
//! and each entry's scan is code of its own (`XScanHeldRef`, `x_scan_one_range_held`).
//!
//! The vector forms (`x_scan_byte_vector.rs`) are one code for three targets: x86-64 with AVX2 and
//! POPCNT, little-endian aarch64 with NEON, which every such CPU has, and WebAssembly built with
//! simd128, as every build of this repository is (`.cargo/config.toml`). What differs is in the
//! lane operations (`x_scan_byte_lanes.rs`): the instructions, and the count of a mask's bits, an
//! instruction or a table of 256 bytes. Other targets (big-endian aarch64) and x86-64 CPUs without
//! both run the plain loops.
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
//! Both stages have a vector form and a plain-loop form (the same values; the plain index loop is
//! left to the compiler's vectorizer). On the workstation (one core, the scan before this switch =
//! the branch-free scan) the vector forms take x0.75 of the time of one protein x the human genome
//! and x0.98-0.99 where most words are candidates (many proteins x a genome, 55 proteins x 16S);
//! the plain loops take x0.79 and x0.83 (the LOSAT Web serial reactor, one protein x E. coli) of
//! the time where few words are candidates, but x1.01-1.06 where most are: their copy of a cell's
//! hits costs more than the copy before. So by default the switch takes the vector forms where the
//! CPU has them (`vector_detected`), and elsewhere the plain loops for sparse tables only: those
//! where at most three tenths of the backbone cells have hits (`X_SPARSE_TENTHS`; decided from `pv`
//! before any presence bytes are built). The first k proteins of AP027131 x E. coli (one core): the
//! plain loops against the scan before took x0.84-0.95 in the LOSAT Web serial reactor and cycles
//! x0.84-0.90 on x86-64 at a fill of 0.09-0.24 (k = 1-8), x1.00 and x0.95 at 0.34 (k = 16), and
//! x1.02-1.03 and x0.99-1.00 at 0.42-0.46.
//!
//! The switch is read once. It is in the strict set (`utils/xswitch.rs`): on unless
//! `LOSAT_X_TBNSCANBYTE=0`; on, it takes the vector forms of both stages for every table on x86-64
//! with AVX2 and POPCNT, on little-endian aarch64 and on WebAssembly, and the plain loops for
//! sparse tables on every other CPU. `LOSAT_X_TBNSCANBYTE=2` takes the plain loops on any CPU for
//! every table, `=3` the plain loops for sparse tables on any CPU. A table of another shape, and
//! without the vector forms a table that is not sparse, is scanned as before (the branch-free scan
//! of `tblastx/x_aascan_bf.rs`). With `LOSAT_X_STATS` set, `main` prints `[X_STATS] TBNSCANBYTE
//! units= calls= vector= twos= steps= holds=` (the units scanned this way, their scan calls,
//! whether the vector forms ran, and the calls that copied in two steps, LOSAT_X_COPYTWO, listed
//! by masks, LOSAT_X_LISTSTEP, and listed subject offsets and copied on held pointers,
//! LOSAT_X_COPYHOLD).
//!
//! EXPERIMENT (LOSAT_X_BXSCANBYTE): blastx's direct seed loop (`blastx/x_seed_scan.rs`) scans its
//! standard table (word size 3, 5-bit letters: every one `fits`) with `x_scan_one_range_byte` too,
//! under its own switch of the same values and CPU policy (`x_mode`). Its presence bytes are built
//! once per table and kept with it (`x_table_presence`; blastx's `Lookup`).
//!
//! LOSAT_X_TBXSCANBYTE: tblastx's unit path scans its group tables of word size 3 with
//! `x_scan_one_range_byte_at`. The table of a short query is compacted (`x_scan_bf.rs` `x_compact`:
//! only the cells with hits, in index order); the scan is the same code with the cell of an index
//! found by the rank of its presence bit (`XLayout`: `XRank`, else `XFull`). Only the copy stage
//! reads cells, so the candidate stage and its bytes do not depend on the layout.

use crate::algorithm::tblastx::blast_aascan::{
    assert_scan_range_bounds, BlastOffsetPair, XNoBase, XScanBase,
};
use crate::algorithm::tblastx::lookup::{
    BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little"),
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[path = "x_scan_byte_vector.rs"]
pub(crate) mod vector;
#[cfg(not(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little"),
    all(target_arch = "wasm32", target_feature = "simd128")
)))]
mod vector {
    /// No vector forms on this target: they need nothing of a list entry.
    pub(super) trait VectorCand: Copy {}
    impl<T: Copy> VectorCand for T {}
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): subject words whose indexes are made before their hits are
/// copied.
const X_BLOCK: usize = 256;

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the index mask of a table of word size 3 and 5-bit letters.
const X_MASK: usize = (1 << 15) - 1;

/// The pairs `write_chain_vector` writes for a chain before its hit count is read.
const X_CHAIN_RUN: usize = 24;
const _: () = assert!(X_CHAIN_RUN.is_multiple_of(4) && X_CHAIN_RUN > AA_HITS_PER_CELL + 1);

/// LOSAT_X_COPYTWO: the hits of a chain that `copy_two` writes without a branch on its hit count (a
/// shorter chain's last ones more than once).
const X_CHAIN_FIXED: usize = 16;
const _: () = assert!(X_CHAIN_FIXED.is_multiple_of(4) && X_CHAIN_FIXED > AA_HITS_PER_CELL + 1);

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): offset-array entries needed after `array_size`. A cell of up
/// to `AA_HITS_PER_CELL` hits is written as `AA_HITS_PER_CELL + 1` pairs, a chain of `n` hits as
/// `n` rounded up to four, or as at least `X_CHAIN_RUN` (`write_chain_vector`): a chain is written
/// only where its `n > AA_HITS_PER_CELL` hits fit, so its run ends at most `X_CHAIN_RUN -
/// (AA_HITS_PER_CELL + 1)` entries after `array_size`.
pub(crate) const X_SCAN_BYTE_SLACK: usize = X_CHAIN_RUN - (AA_HITS_PER_CELL + 1);
const _: () = assert!(X_SCAN_BYTE_SLACK > AA_HITS_PER_CELL);

/// A table is sparse when at most `X_SPARSE_TENTHS` tenths of its backbone cells have hits
/// (presence bytes of 1): the plain loops then win (`XScanByte::Sparse`).
const X_SPARSE_TENTHS: usize = 3;

// No NCBI counterpart: the type of a list entry; the candidates and their order are NCBI's.
/// EXPERIMENT (LOSAT_X_COPYHOLD): a word's subject offset as the entry of a block's candidate list
/// (module text): the copies that hold their pointers through the block (`copy_two`, and
/// `copy_block_hold` with `LOSAT_X_COPYTWO=0`) read it.
/// `repr(transparent)`: a list of them is a list of `u32`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(transparent)]
pub(crate) struct XOff(u32);

// No NCBI counterpart: the type of a list entry; the candidates and their order are NCBI's.
/// An entry of a block's candidate list: the word's position in its block (`u16`; the plain loops,
/// and the vector forms with `LOSAT_X_COPYHOLD=0`) or its subject offset (`XOff`; the vector forms,
/// LOSAT_X_COPYHOLD).
trait XCand: vector::VectorCand {
    /// The entry of word `k` of the block that starts at `block_first`.
    fn of(k: usize, block_first: usize) -> Self;
    /// The word's position in the block that starts at `block_first`.
    fn word(self, block_first: usize) -> usize;
    /// The word's subject offset (its block starts at `block_first`).
    fn s_off(self, block_first: usize) -> u32;
}

impl XCand for u16 {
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
}

impl XCand for XOff {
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
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): how the unit path scans a table that `fits`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum XScanByte {
    /// As before the switch (the branch-free scan of `tblastx/x_aascan_bf.rs`).
    Off,
    /// `x_scan_one_range_byte`; `vector` = the vector forms of both stages.
    On { vector: bool },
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

// No NCBI counterpart: reads LOSAT_X_TBNSCANBYTE once and detects CPU features; it does not
// change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the scan of the unit path. LOSAT_X_TBNSCANBYTE is a switch of
/// the strict set, on unless it is `0`. On, it takes the vector forms where the CPU has
/// them, and elsewhere the plain loops for sparse tables only (the plain loops lose where most
/// words are candidates, see the module text); `2` takes the plain loops on any CPU and table, `3`
/// the plain loops for sparse tables on any CPU.
pub(crate) fn x_scan_byte() -> XScanByte {
    static MODE: std::sync::OnceLock<XScanByte> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| x_mode("LOSAT_X_TBNSCANBYTE"))
}

// No NCBI counterpart: reads a switch and detects CPU features; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE, LOSAT_X_BXSCANBYTE, LOSAT_X_TBXSCANBYTE): the scan that the
/// strict-set switch `name` (one of these three) asks for on this CPU, read now (the callers keep
/// it): `x_scan_byte`'s values (on aarch64 tblastx's tables of the full backbone do without the
/// vector forms, `x_tbx_scan_byte`).
pub(crate) fn x_mode(name: &str) -> XScanByte {
    let value = crate::utils::xswitch::value(name, 1..=3, 1);
    let vector = !matches!(value, Some(2 | 3)) && vector_detected();
    if value == Some(2) || (value.is_some() && vector) {
        XScanByte::On { vector }
    } else if value.is_some() {
        XScanByte::Sparse
    } else {
        XScanByte::Off
    }
}

// No NCBI counterpart: detects CPU features; it does not change any value NCBI computes.
/// Whether this CPU has the vector forms (`x_scan_byte_vector.rs`): on x86-64 AVX2 and POPCNT
/// (`list_mask` counts a step's candidates with POPCNT; every CPU with AVX2 has it, so a CPU with
/// AVX2 and without POPCNT takes the forms of one without AVX2), on little-endian aarch64 always
/// (NEON), on WebAssembly where the build has simd128, on other targets never.
pub(crate) fn vector_detected() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("popcnt")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        cfg!(any(
            all(target_arch = "aarch64", target_endian = "little"),
            all(target_arch = "wasm32", target_feature = "simd128")
        ))
    }
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): whether `x_scan_one_range_byte` can scan this table (word
/// size 3, 5-bit letters, a 15-bit mask).
pub(super) fn fits(lookup: &BlastAaLookupTable) -> bool {
    lookup.word_length == 3 && lookup.charsize == 5 && lookup.mask as usize == X_MASK
}

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the presence bytes of a table (`build_presence`), one byte
/// per index of the 15-bit space, each 0 or 1, and the number of its cells. Only `build_presence`
/// makes them, so the scan may move its list of candidates on by a word's byte without a test
/// (`list`), and reads the cell of a candidate unchecked in a table with these cells
/// (`XByteTable::new` and `compact` check that once, and an `XScanHeldOf` scans that one checked
/// pair for its life): of a table of the full backbone the bytes at and past `cells` are 0, and of
/// a compacted one a byte of 1 has a rank below `cells` (`rank`).
#[derive(Clone)]
pub(crate) struct XPresence {
    bytes: Arc<[u8; X_MASK + 1]>,
    cells: usize,
    /// Of a compacted table (`x_scan_bf.rs` `x_compact`): where the cell of a byte of 1 is, made
    /// from the same presence vector as `bytes`. `None` for a table of the full backbone.
    rank: Option<Arc<XRankWords>>,
}

/// The presence vector of a compacted table by words: the bits, and the number of bits set in the
/// words before (`x_scan_bf.rs` `x_rank`), side by side because a cell's place needs both.
type XRankWords = [[u32; 2]; (X_MASK + 1) >> PV_ARRAY_BTS];

impl XPresence {
    /// Whether these are a compacted table's.
    #[inline(always)]
    pub(crate) fn compact(&self) -> bool {
        self.rank.is_some()
    }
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
/// inside the backbone whatever `pv` holds). Of a compacted table (`compact`; `x_scan_bf.rs`
/// `x_compact`) 1 where `pv` has the bit: its backbone has a cell for every set bit.
fn build_presence(lookup: &BlastAaLookupTable, compact: bool) -> XPresence {
    let (pv, end) = if compact {
        (&lookup.pv[..], X_MASK + 1)
    } else {
        (lookup.x_backbone_pv(), lookup.backbone.len())
    };
    let bytes: Arc<[u8]> = (0..=X_MASK)
        .map(|ix| {
            let bit = pv
                .get(ix >> PV_ARRAY_BTS)
                .map_or(0, |word| ((word >> (ix & PV_ARRAY_MASK)) & 1) as u8);
            if ix < end {
                bit
            } else {
                0
            }
        })
        .collect();
    let rank = compact.then(|| {
        let mut words: XRankWords = [[0; 2]; (X_MASK + 1) >> PV_ARRAY_BTS];
        let mut before = 0;
        for (w, word) in words.iter_mut().enumerate() {
            let bits = pv.get(w).copied().unwrap_or(0);
            *word = [bits, before];
            before += bits.count_ones();
        }
        assert_eq!(
            before as usize,
            lookup.backbone.len(),
            "a compacted table has a cell for every presence bit"
        );
        Arc::new(words)
    });
    XPresence {
        bytes: bytes.try_into().expect("one byte per index"),
        cells: lookup.backbone.len(),
        rank,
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
/// before. tblastx's unit-group tables of the full backbone (LOSAT_X_TBXSCANBYTE) ask here, the
/// compacted ones `x_compact_table_takes`; the bytes are built once the query batch's tables are
/// made (`x_build_presence`).
pub(crate) fn x_table_takes(mode: XScanByte, lookup: &BlastAaLookupTable) -> bool {
    mode.on() && fits(lookup) && (mode != XScanByte::Sparse || sparse(lookup))
}

// No NCBI counterpart: chooses LOSAT's scan; it does not change any value NCBI computes.
/// LOSAT_X_TBXSCANBYTE: `x_table_takes` for a compacted table: `mode` scans every table and this one
/// `fits`. Without the vector forms (`Sparse`) such a table keeps the branch-free scan, which finds
/// the same cells.
pub(crate) fn x_compact_table_takes(mode: XScanByte, lookup: &BlastAaLookupTable) -> bool {
    matches!(mode, XScanByte::On { .. }) && fits(lookup)
}

// No NCBI counterpart: the presence vector in another layout; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): the presence bytes of a table that `fits` (`build_presence`),
/// compacted or not, for a caller that decided with `x_table_takes` or `x_compact_table_takes`.
pub(crate) fn x_build_presence(lookup: &BlastAaLookupTable, compact: bool) -> XPresence {
    debug_assert!(fits(lookup), "presence bytes of a table that does not fit");
    build_presence(lookup, compact)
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
    x_table_takes(mode, lookup).then(|| build_presence(lookup, false))
}

// No NCBI counterpart: LOSAT_X_STATS counters; they do not change any value NCBI computes.
/// Units scanned by `x_scan_one_range_byte`, their scan calls, the calls whose vector copy went
/// in two steps (`[0]`, `[1]`, `[2]`, `twos=`; LOSAT_X_COPYTWO), the calls whose vector candidate
/// stage listed by masks (`[3]`, `steps=`; LOSAT_X_LISTSTEP), and the calls whose vector forms
/// listed subject offsets and copied on held pointers (`[4]`, `holds=`; LOSAT_X_COPYHOLD).
static COUNTS: [AtomicU64; 5] = [const { AtomicU64::new(0) }; 5];

/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): counts one unit and its `calls` for the
/// `[X_STATS] TBNSCANBYTE` line (`LOSAT_X_STATS` set).
pub(crate) fn x_count_unit(calls: u64) {
    if crate::algorithm::tblastx::x_aascan_bf::x_stats() {
        COUNTS[0].fetch_add(1, Ordering::Relaxed);
        COUNTS[1].fetch_add(calls, Ordering::Relaxed);
        if x_list_offsets(x_scan_byte()) && x_copy_two() {
            COUNTS[2].fetch_add(calls, Ordering::Relaxed);
        }
        if x_scan_byte() == (XScanByte::On { vector: true }) && x_list_step() {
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
    let [units, calls, twos, steps, holds] = COUNTS.each_ref().map(|c| c.load(Ordering::Relaxed));
    let mode = x_scan_byte_if_read();
    if units > 0 {
        let vector = matches!(mode, Some(XScanByte::On { vector: true }));
        crate::report::ostream::diag_line!(
            "[X_STATS] TBNSCANBYTE units={units} calls={calls} vector={vector} twos={twos} \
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
        XByteTable::new(lookup, presence),
        subject,
        offset_pairs,
        array_size,
        s_range,
        XNoBase,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (cited at `scan`).
/// `x_scan_one_range_byte` on a checked `table` of either layout (`XLayout`), with `base` added to
/// every subject offset it writes (`XScanBase`; the scans of TBLASTX's unit path, `x_scan_bf.rs`
/// `x_scan_subject_byte`).
#[allow(clippy::too_many_arguments)]
#[inline(never)]
pub(crate) fn x_scan_one_range_byte_at<B: XScanBase, L: XLayout>(
    mode: XScanByte,
    table: XByteTable<'_, L>,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    let mut positions;
    let mut offsets;
    let held = &mut if x_list_offsets(mode) {
        offsets = XScanHeldOf::<XOff, L>::new(table);
        XScanHeldRef::Offsets(&mut offsets)
    } else {
        positions = XScanHeldOf::<u16, L>::new(table);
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
/// `scan::<XOff>`; both give the same values with every form (a `held` made for the vector forms
/// and scanned with the plain loops runs their code on its subject offsets).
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
fn x_scan_one_range_held_at<B: XScanBase, L: XLayout>(
    mode: XScanByte,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    held: &mut XScanHeldRef<'_, '_, L>,
    base: B,
) -> i32 {
    let vector = mode == XScanByte::On { vector: true };
    match (mode, held) {
        (XScanByte::Off, _) => unreachable!("x_scan_one_range_byte with the switch off"),
        (_, XScanHeldRef::Positions(held)) => scan::<u16, B, L>(
            vector,
            x_copy_two(),
            x_list_step(),
            subject,
            offset_pairs,
            array_size,
            s_range,
            held,
            base,
        ),
        (_, XScanHeldRef::Offsets(held)) => scan::<XOff, B, L>(
            vector,
            x_copy_two(),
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

// No NCBI counterpart: NCBI's backbone has a cell for every index.
/// Where a table keeps the cell of an index: in the full backbone at the index itself (`XFull`), in
/// a compacted one (`x_scan_bf.rs` `x_compact`) at the rank of its presence bit (`XRank`). The scan
/// on presence bytes is one code for both; only the copy stage asks (`Table::cell`).
pub(crate) trait XLayout: Copy {
    /// The cell of index `ix` in the backbone that starts at `backbone`.
    ///
    /// # Safety
    /// `backbone` is the backbone of this layout's table, which has a cell for `ix`.
    unsafe fn cell(self, backbone: *const BackboneCell, ix: usize) -> *const BackboneCell;
}

/// The layout of NCBI's table: a cell for every index.
#[derive(Clone, Copy)]
pub(crate) struct XFull;

impl XLayout for XFull {
    #[inline(always)]
    unsafe fn cell(self, backbone: *const BackboneCell, ix: usize) -> *const BackboneCell {
        // SAFETY: (caller) `ix` is below the backbone's length.
        unsafe { backbone.add(ix) }
    }
}

/// The layout of a compacted table: a cell for every set presence bit, in index order.
#[derive(Clone, Copy)]
pub(crate) struct XRank<'a> {
    words: &'a XRankWords,
    /// The number of bits set in `words`.
    cells: usize,
}

impl XLayout for XRank<'_> {
    #[inline(always)]
    unsafe fn cell(self, backbone: *const BackboneCell, ix: usize) -> *const BackboneCell {
        // SAFETY: (caller) `ix` has a cell, so it is at most `X_MASK`, and `words` has a word for
        // every index up to that.
        let [bits, before] = unsafe { *self.words.get_unchecked(ix >> PV_ARRAY_BTS) };
        let below = bits & ((1u32 << (ix & PV_ARRAY_MASK)) - 1);
        // The vector copies, where this runs by default, are compiled with POPCNT on x86-64.
        let at = before as usize + below.count_ones() as usize;
        debug_assert!(at < self.cells, "rank {at} past the {} cells", self.cells);
        // SAFETY: (caller) the bit of `ix` is set in `words`, so its rank is below the number of
        // set bits, the number of cells of the backbone (`XByteTable::compact`).
        unsafe { backbone.add(at) }
    }
}

// No NCBI counterpart: LOSAT's check that presence bytes belong to the table scanned; NCBI's
// presence vector is part of its table.
/// EXPERIMENT (LOSAT_X_TBNSCANBYTE): a table that `fits` and presence bytes that name only cells it
/// has, checked once (`new` for a table of the full backbone, `compact` for a compacted one, the
/// only ways to make one): every byte of 1 has its cell inside this table's backbone
/// (`XPresence`), so `scan` reads the cell of a candidate unchecked. Whether the bytes are those
/// of this very table is the caller's part: another table's give wrong hits, not a read outside. An
/// `XScanHeldOf` keeps one for its life (`XScanHeldOf::new`), so the candidates of a held block are
/// always those of the table and bytes it scans. It keeps the bytes themselves, so a scan reads
/// their address once (`scan`), not through the `XPresence` in every block.
#[derive(Clone, Copy)]
pub(crate) struct XByteTable<'a, L = XFull> {
    lookup: &'a BlastAaLookupTable,
    presence: &'a [u8; X_MASK + 1],
    layout: L,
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
            !presence.compact() && presence.cells <= lookup.backbone.len(),
            "LOSAT_X_TBNSCANBYTE: presence bytes of a table of {} cells for a table of {}",
            presence.cells,
            lookup.backbone.len()
        );
        XByteTable {
            lookup,
            presence: &presence.bytes,
            layout: XFull,
        }
    }
}

impl<'a> XByteTable<'a, XRank<'a>> {
    /// LOSAT_X_TBXSCANBYTE: a compacted table (`x_scan_bf.rs` `x_compact`) and its `presence`, after
    /// the checks.
    #[inline(always)]
    pub(crate) fn compact(lookup: &'a BlastAaLookupTable, presence: &'a XPresence) -> Self {
        assert!(
            fits(lookup),
            "LOSAT_X_TBXSCANBYTE: table of word size {}",
            lookup.word_length
        );
        // A byte of 1 has a rank below `presence.cells`.
        let Some(words) = presence
            .rank
            .as_deref()
            .filter(|_| presence.cells == lookup.backbone.len())
        else {
            panic!(
                "LOSAT_X_TBXSCANBYTE: presence bytes of a table of {} cells for a compacted table of {}",
                presence.cells,
                lookup.backbone.len()
            );
        };
        XByteTable {
            lookup,
            presence: &presence.bytes,
            layout: XRank {
                words,
                cells: presence.cells,
            },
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
/// entry (`XCand`: `u16`, or `XOff` with LOSAT_X_COPYHOLD), `L` the table's layout.
#[repr(C)]
pub(crate) struct XScanHeldOf<'a, T, L = XFull> {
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
    table: XByteTable<'a, L>,
}

/// EXPERIMENT (LOSAT_X_COPYHOLD): a held block of a scan (`XScanHeldOf`), by reference, with its
/// list entry: the words' positions (`u16`), or their subject offsets (`XOff`) for the vector forms
/// with LOSAT_X_COPYHOLD on (`x_list_offsets`; module text). Each is scanned by code of its own
/// (`x_scan_one_range_held`). The caller owns the block, a variable of its entry's type made in
/// place (`XScanHeldOf::new`), so choosing the entry moves no block (an enum of the blocks
/// themselves was made in a temporary and copied where it was kept: 1,568 bytes per tblastn unit,
/// a cost on `-db` searches of many short subjects).
pub(crate) enum XScanHeldRef<'h, 'a, L = XFull> {
    /// The list of the plain loops, and of the vector forms with `LOSAT_X_COPYHOLD=0`.
    Positions(&'h mut XScanHeldOf<'a, u16, L>),
    /// The list of the vector forms with LOSAT_X_COPYHOLD (the copies of `copy_two` and
    /// `copy_block_hold`).
    Offsets(&'h mut XScanHeldOf<'a, XOff, L>),
}

// No NCBI counterpart: chooses LOSAT's list entry; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_COPYHOLD): whether the held blocks of the scans of `mode` list subject
/// offsets (`XScanHeldOf<XOff>`): `mode` takes the vector forms and LOSAT_X_COPYHOLD is on. Else
/// they list positions (`XScanHeldOf<u16>`).
#[inline(always)]
pub(crate) fn x_list_offsets(mode: XScanByte) -> bool {
    mode == (XScanByte::On { vector: true }) && x_copy_hold()
}

impl<'a, T: Copy, L> XScanHeldOf<'a, T, L> {
    /// One that holds nothing, for the scans of `table`. Inlined, so that a variable made with it
    /// is written in place (its arrays are left unwritten).
    #[inline(always)]
    pub(crate) fn new(table: XByteTable<'a, L>) -> Self {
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

// No NCBI counterpart: reads LOSAT_X_COPYTWO once; it does not change any value NCBI computes.
/// LOSAT_X_COPYTWO: whether the vector copy of a list of subject offsets goes in two steps
/// (`copy_two`, module text). A switch of the strict set, on unless it is `0`.
fn x_copy_two() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_COPYTWO"))
}

// No NCBI counterpart: reads LOSAT_X_LISTSTEP once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_LISTSTEP): whether the vector candidate stage lists by masks (`list_mask`,
/// module text). A switch of the strict set, on unless it is `0`.
fn x_list_step() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_LISTSTEP"))
}

// No NCBI counterpart: reads LOSAT_X_COPYHOLD once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_COPYHOLD): whether the vector forms list subject offsets and copy on
/// pointers held through the block (`copy_two`, or `copy_block_hold` with `LOSAT_X_COPYTWO=0`;
/// module text). A switch of the strict set, on unless it is `0`.
fn x_copy_hold() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_COPYHOLD"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-127
/// The scan of one call (module text), with the vector forms when `vector` (and their copy in
/// two steps when `two`, LOSAT_X_COPYTWO; their list by masks when `step`, LOSAT_X_LISTSTEP) on the
/// table and presence bytes of `held` (`XByteTable`); the block where it stops is kept in `held`,
/// and copied on from there when this call resumes it. `T` is the list entry (`XCand`;
/// LOSAT_X_COPYHOLD). `base` is added once a block to the subject offset of its first word, from
/// which both stages name the block's words, so no candidate and no hit pays for it.
#[allow(clippy::too_many_arguments)]
fn scan<T: XCand, B: XScanBase, L: XLayout>(
    vector: bool,
    two: bool,
    step: bool,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    held: &mut XScanHeldOf<'_, T, L>,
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
    debug_assert!(
        !vector || vector_detected(),
        "vector forms on a CPU without them"
    );
    // NCBI's loop reads `subject[s + 2]` for every `s <= s_last`. The callers keep every word in
    // `subject`: TBLASTN's `x_scan_unit` does not scan a raised first-range word past it
    // (aa_ungapped.c:499-500), and BLASTX pads its subject (`x_scan_bytes`). The check is that
    // of every amino-acid scan (word size 3: `XByteTable` checked that the table `fits`).
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), 3, s_range);
    // The table and presence bytes of every call with `held`, checked once (`XByteTable`).
    let XByteTable {
        lookup,
        presence,
        layout,
    } = held.table;
    let table = Table {
        backbone: lookup.backbone.as_ptr(),
        overflow: lookup.overflow.as_ptr(),
        overflow_len: lookup.overflow.len(),
        layout,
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
                vector,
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
        // `cells`, at most this table's (`XByteTable::new`), or at the set bits of the words that
        // rank them, as many as this table has cells (`XByteTable::compact`), so every candidate
        // has its cell in the backbone; `dest` has `array_size + X_SCAN_BYTE_SLACK` entries; the
        // vector forms only when the caller detected them.
        let (total, stop) = unsafe {
            copy_any(
                vector,
                two,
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
/// The candidate stage of a block (`candidates`, or `candidates_vector` when `vector`, listing by
/// masks when `step` too). The list form is chosen here, once per block and before the stage, so
/// each form is code of its own (`candidates_vector::<T, true>`, `candidates_vector::<T, false>`).
/// `T` is the list entry of the block that starts at `block_first` (`XCand`; LOSAT_X_COPYHOLD).
#[inline(always)]
fn candidates_any<T: XCand>(
    vector: bool,
    step: bool,
    letters: &[u8],
    presence: &[u8; X_MASK + 1],
    index: &mut [MaybeUninit<u16>; X_BLOCK],
    cand: &mut [MaybeUninit<T>; X_BLOCK],
    block_first: usize,
) -> usize {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if vector {
        // SAFETY: the vector forms only when the caller detected them (`vector_detected`); every
        // presence byte is 0 or 1 (as at `candidates`' call of `list`).
        return unsafe {
            if step {
                vector::candidates_vector::<T, true>(letters, presence, index, cand, block_first)
            } else {
                vector::candidates_vector::<T, false>(letters, presence, index, cand, block_first)
            }
        };
    }
    let _ = (vector, step);
    candidates(letters, presence, index, cand, block_first)
}

/// The copy stage of `held`'s block from its candidate `first` (`copy`, or `copy_vector` when
/// `vector`; for a list of subject offsets the copies that hold their pointers, `copy_two` when
/// `two` and `copy_hold`: `VectorCand::copy_of`, LOSAT_X_COPYHOLD).
///
/// # Safety
/// As `copy_block`; the CPU has the vector forms when `vector`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_any<T: XCand, L: XLayout>(
    vector: bool,
    two: bool,
    table: &Table<L>,
    dest: *mut BlastOffsetPair,
    held: &XScanHeldOf<'_, T, L>,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if vector && two {
        return T::copy_of::<true, L>(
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
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if vector {
        return T::copy_of::<false, L>(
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
    let _ = (vector, two);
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
struct Table<L> {
    backbone: *const BackboneCell,
    overflow: *const i32,
    overflow_len: usize,
    layout: L,
}

impl<L: XLayout> Table<L> {
    /// The cell of index `ix`.
    ///
    /// # Safety
    /// The table has a cell for `ix`.
    #[inline(always)]
    unsafe fn cell(&self, ix: usize) -> *const BackboneCell {
        // SAFETY: (caller) as `XLayout::cell`; `backbone` and `layout` are of one table.
        unsafe { self.layout.cell(self.backbone, ix) }
    }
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
    // SAFETY: every entry of `index` was written above, masked with `mask`, which is `X_MASK`.
    // Every presence byte is 0 or 1: the scan's presence bytes are an `XPresence`'s (`XByteTable`,
    // made only by its `new` and `compact`), and the unit tests check theirs (`run_candidates`).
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
unsafe fn copy<T: XCand, L: XLayout>(
    table: &Table<L>,
    dest: *mut BlastOffsetPair,
    index: &[MaybeUninit<u16>; X_BLOCK],
    cand: &[MaybeUninit<T>; X_BLOCK],
    n: usize,
    first: usize,
    block_first: usize,
    totalhits: i32,
    array_size: i32,
) -> (i32, Option<u32>) {
    copy_block::<T, L, false>(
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
/// met without that room takes the test whatever its size. `VECTOR` = the vector writes (`write`).
/// `T` is the list entry (`XCand`; with the vector writes `u16`: a list of `XOff` takes `copy_two`
/// or `copy_block_hold`, LOSAT_X_COPYHOLD).
///
/// # Safety
/// `cand[..n]` and the indexes of the words they name are written (the candidate stage), and
/// `table` has a cell for each of those indexes; `dest` has `array_size +
/// X_SCAN_BYTE_SLACK` entries; the CPU has the vector forms when `VECTOR`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
unsafe fn copy_block<T: XCand, L: XLayout, const VECTOR: bool>(
    table: &Table<L>,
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
                let cell = table.cell(*index.add(e.word(block_first)) as usize);
                let numhits = (*cell).num_used;
                if numhits as usize > AA_HITS_PER_CELL {
                    break (e, cell, numhits);
                }
                write_cell::<VECTOR>(dest.add(totalhits as usize), cell, e.s_off(block_first));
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
            write_chain::<L, VECTOR>(table, d, cell, numhits as usize, s_off);
            totalhits += numhits;
        } else {
            let e = *cand.add(i);
            let cell = table.cell(*index.add(e.word(block_first)) as usize);
            let numhits = (*cell).num_used;
            let s_off = e.s_off(block_first);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:96,118-123
            // (cited above)
            if numhits > array_size - totalhits {
                return (totalhits, Some(s_off));
            }
            let d = dest.add(totalhits as usize);
            write::<L, VECTOR>(table, d, cell, numhits as usize, s_off);
            totalhits += numhits;
        }
        i += 1;
    }
    (totalhits, None)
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
unsafe fn write<L: XLayout, const VECTOR: bool>(
    table: &Table<L>,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    if numhits <= AA_HITS_PER_CELL {
        write_cell::<VECTOR>(d, cell, s_off);
    } else {
        write_chain::<L, VECTOR>(table, d, cell, numhits, s_off);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:100-102,110-114
/// Writes the hits of `cell`, a cell of up to `AA_HITS_PER_CELL` hits (subject offset `s_off`), at
/// `d` as `AA_HITS_PER_CELL` pairs (the vector form `AA_HITS_PER_CELL + 1`), of which the
/// first `num_used` are the hits; the others are not part of the result.
///
/// # Safety
/// `cell` is a backbone cell of up to `AA_HITS_PER_CELL` hits; `d` has room for its hits and
/// `X_SCAN_BYTE_SLACK` entries more; the CPU has the vector forms when `VECTOR`.
#[inline(always)]
unsafe fn write_cell<const VECTOR: bool>(
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    s_off: u32,
) {
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if VECTOR {
        return vector::write_cell_vector(d, cell, s_off);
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
/// the cell's hits are not part of the result; it writes at most three of them (with
/// `VECTOR`, at most `X_CHAIN_RUN - 4` when it has fewer hits than that), and reads past its query
/// offsets only while they stay inside the overflow array (else its last pairs are written one by
/// one).
///
/// # Safety
/// `cell` is a backbone cell of `table` of `numhits > AA_HITS_PER_CELL` hits; `d` has room for
/// them and `X_SCAN_BYTE_SLACK` entries more; the CPU has the vector forms when `VECTOR`.
#[inline(always)]
unsafe fn write_chain<L: XLayout, const VECTOR: bool>(
    table: &Table<L>,
    d: *mut BlastOffsetPair,
    cell: *const BackboneCell,
    numhits: usize,
    s_off: u32,
) {
    debug_assert!(numhits == (*cell).num_used as usize && numhits > AA_HITS_PER_CELL);
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    ))]
    if VECTOR {
        return vector::write_chain_vector(table, d, cell, numhits, s_off);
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
fn chain_whole<L>(table: &Table<L>, cursor: usize, numhits: usize) -> usize {
    if cursor + numhits.next_multiple_of(4) <= table.overflow_len {
        numhits.next_multiple_of(4)
    } else {
        numhits & !3
    }
}

#[cfg(test)]
#[path = "x_scan_byte_tests.rs"]
mod tests;
