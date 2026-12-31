//! The codons of a nucleotide subject held as 2-bit bases, translated from its packed bytes: the
//! one kernel of TBLASTN's packed subjects (`tblastn::x_subject_translate`) and of TBLASTX's
//! subjects (`translation::x_frames_on_pool`, `LOSAT_X_TBXPACKXLATE`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
//! NCBI translates a subject of the preliminary search from its compressed bytes: one table of 64
//! residues per strand (`XCodonTables`) and one table read per codon.
//!
//! `x_phase_residues` writes the codons of one phase on both strands, `x_phase_one` those of one
//! strand: 32 codons at a time with AVX2 (`LOSAT_X_TBNXLATESIMD`), 16 at a time with 128 bits where
//! AVX2 does not run (`LOSAT_X_TBNXLATE128`: wasm32 simd128, and x86-64 with SSSE3 and SSE4.1; on
//! aarch64 64 at a time, `x_packed_translate_neon.rs`), elsewhere eight at a time from one word. The
//! bytes may start at any byte of a sequence and go on past the codons asked for.

use crate::utils::genetic_code::GeneticCode;
use crate::utils::matrix::aa_char_to_ncbistdaa;
use anyhow::Result;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

// No NCBI counterpart: counter for LOSAT_X_STATS that tells how the packed subjects were
// translated; it does not change any value NCBI computes.
/// The codons of packed subjects read by the vector loop (`[0]`) and by the word loop or one at
/// a time (`[1]`).
static PACKED_CODONS: [AtomicU64; 2] = [AtomicU64::new(0), AtomicU64::new(0)];

// No NCBI counterpart: adds to the counter above; it does not change any value NCBI computes.
/// Counts `all` codons, `vector` of them read by the vector loop.
pub(crate) fn x_count_codons(vector: usize, all: usize) {
    if all > 0 && crate::utils::xstats::on() {
        PACKED_CODONS[0].fetch_add(vector as u64, Ordering::Relaxed);
        PACKED_CODONS[1].fetch_add((all - vector) as u64, Ordering::Relaxed);
    }
}

/// The summary line (printed by `main` at exit) with LOSAT_X_STATS: the codons of packed subjects
/// read by the vector loop and by the others.
// No NCBI counterpart: prints the counter above; it does not change any value NCBI computes.
pub(crate) fn print_summary() {
    if crate::utils::xstats::on() {
        let [vector, scalar] = PACKED_CODONS
            .each_ref()
            .map(|codons| codons.load(Ordering::Relaxed));
        if vector + scalar > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] TBNXLATESIMD codons_vector={vector} codons_scalar={scalar}"
            );
        }
    }
}

/// The residue (ncbistdaa) of every codon of one genetic code,
/// by the three ncbi2na values of the plus strand in sequence order.
// No NCBI counterpart for the type: the two arrays are NCBI's `translation_table` and
// `translation_table_rc` (see `x_codon_tables`).
pub(crate) struct XCodonTables {
    /// The codon read on the plus strand.
    pub(crate) forward: [u8; 64],
    /// The codon read on the minus strand at the same three bases.
    pub(crate) reverse: [u8; 64],
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:999-1002,1022-1037
// `s_BlastGetTranslationTable`: the forward table is indexed by the three ncbi2na values of a
// codon, and the reverse-complement table by the three values as they stand on the plus strand
// (the codon of the minus strand is their complements, 3 - value, in the opposite order). NCBI
// reads the residue from the genetic-code string; here each entry is what the reference path
// gives for that codon as letters (`GeneticCode::get`, then `aa_char_to_ncbistdaa`, the two
// calls of `tblastx::translation::codon_to_aa_ncbistdaa`), so a table read returns the
// reference path's residue. The tables of a genetic code are made once per process.
/// The two codon tables of the genetic code `db_gencode`.
pub(crate) fn x_codon_tables(db_gencode: u8) -> Result<&'static XCodonTables> {
    static TABLES: [OnceLock<XCodonTables>; 256] = [const { OnceLock::new() }; 256];
    let cell = &TABLES[db_gencode as usize];
    if let Some(tables) = cell.get() {
        return Ok(tables);
    }
    let code = GeneticCode::try_from_id(db_gencode).map_err(anyhow::Error::msg)?;
    Ok(cell.get_or_init(|| {
        const LETTERS: [u8; 4] = *b"ACGT";
        let residue = |codon: [u8; 3]| {
            aa_char_to_ncbistdaa(code.get(&[
                LETTERS[codon[0] as usize],
                LETTERS[codon[1] as usize],
                LETTERS[codon[2] as usize],
            ]))
        };
        let mut tables = XCodonTables {
            forward: [0; 64],
            reverse: [0; 64],
        };
        for index1 in 0..4u8 {
            for index2 in 0..4u8 {
                for index3 in 0..4u8 {
                    let index = x_codon_index(&[index1, index2, index3]);
                    tables.forward[index] = residue([index1, index2, index3]);
                    tables.reverse[index] = residue([3 - index3, 3 - index2, 3 - index1]);
                }
            }
        }
        tables
    }))
}

/// The two codon tables of `code` (`x_codon_tables` of its id).
pub(crate) fn x_code_tables(code: &GeneticCode) -> &'static XCodonTables {
    x_codon_tables(code.id()).expect("the id of a GeneticCode names a genetic code")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1035
// The index of three ncbi2na values in a codon table. The values are below 4, so the mask
// changes nothing; it tells the compiler that the index is below 64.
/// Where a codon is in a table of `XCodonTables`.
#[inline(always)]
pub(crate) fn x_codon_index(codon: &[u8]) -> usize {
    (((codon[0] as usize) << 4) | ((codon[1] as usize) << 2) | (codon[2] as usize)) & 63
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:544-553
// The six bits of the codon at base `p`, from the packed bytes (4 bases per byte from the high
// bits): bits `2 * (p % 4)` on of byte `p / 4`, running into the next byte when `p % 4 >= 2`
// (which then holds base `p + 2`).
/// EXPERIMENT (LOSAT_X_TBNSTORE): the codon-table index of the codon at base `p`
/// (`p + 3 <= length`).
#[inline(always)]
fn x_packed_codon(packed: &[u8], p: usize) -> usize {
    let at = p >> 2;
    let pair = (u16::from(packed[at]) << 8) | u16::from(packed.get(at + 1).copied().unwrap_or(0));
    usize::from((pair >> (10 - 2 * (p & 3))) & 63)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596
// NCBI's fast loop reads three bytes for four codons. Here one phase's codons `j..j + 8` are
// the 48 bits after bit `2 * phase` of the eight bytes from byte `6 * j / 8` (24 bases per six
// bytes), read as one big-endian word; the vector loop (`x_phase_residues_avx2`) does 32 at a
// time first, the codons after the last whole group come one at a time.
/// EXPERIMENT (LOSAT_X_TBNSTORE): the residues of the `codons` codons at bases `phase`,
/// `phase + 3`, ... of `packed`: codon `j` at `plus[j]` (forward table) and `minus[codons - 1 - j]`
/// (reverse table), slices of `codons` residues. Returns the codons the vector loop read.
pub(crate) fn x_phase_residues(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    plus: &mut [u8],
    minus: &mut [u8],
    simd: bool,
) -> usize {
    assert!(phase < 3 && plus.len() == codons && minus.len() == codons);
    let mut done = 0;
    #[cfg(target_arch = "x86_64")]
    match x_vector_loop(simd) {
        XVectorLoop::Avx2 => {
            // SAFETY: the CPU has AVX2; the bounds are checked inside.
            done = unsafe { x_phase_residues_avx2(packed, phase, codons, tables, plus, minus) };
        }
        XVectorLoop::W128 => {
            // SAFETY: the CPU has SSSE3 and SSE4.1; the bounds are checked inside.
            done = unsafe { x_phase_residues_w128(packed, phase, codons, tables, plus, minus) };
        }
        XVectorLoop::Words => {}
    }
    #[cfg(any(
        all(target_arch = "wasm32", target_feature = "simd128"),
        target_arch = "aarch64"
    ))]
    if x_vector_loop(simd) == XVectorLoop::W128 {
        // SAFETY: simd128 or NEON is part of the build; the bounds are checked inside.
        done = unsafe { x_phase_residues_w128(packed, phase, codons, tables, plus, minus) };
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128"),
        target_arch = "aarch64"
    )))]
    let _ = simd;
    let vector = done;
    done = match phase {
        0 => x_phase_words::<0>(packed, codons, tables, plus, minus, done),
        1 => x_phase_words::<1>(packed, codons, tables, plus, minus, done),
        _ => x_phase_words::<2>(packed, codons, tables, plus, minus, done),
    };
    for j in done..codons {
        let codon = x_packed_codon(packed, phase + 3 * j);
        plus[j] = tables.forward[codon];
        minus[codons - 1 - j] = tables.reverse[codon];
    }
    vector
}

/// EXPERIMENT (LOSAT_X_TBNSTORE): [`x_phase_residues`] by groups of eight codons from codon
/// `from` (a multiple of 8) while the group's eight bytes are in `packed`; returns the codons done.
#[inline(always)]
fn x_phase_words<const PHASE: usize>(
    packed: &[u8],
    codons: usize,
    tables: &XCodonTables,
    plus: &mut [u8],
    minus: &mut [u8],
    from: usize,
) -> usize {
    let mut j = from;
    while j + 8 <= codons && j / 8 * 6 + 8 <= packed.len() {
        let at = j / 8 * 6;
        let word = u64::from_be_bytes(packed[at..at + 8].try_into().unwrap());
        let plus8: &mut [u8; 8] = (&mut plus[j..j + 8]).try_into().unwrap();
        let minus8: &mut [u8; 8] = (&mut minus[codons - j - 8..codons - j]).try_into().unwrap();
        for i in 0..8 {
            let codon = ((word >> (58 - 2 * PHASE - 6 * i)) & 63) as usize;
            plus8[i] = tables.forward[codon];
            minus8[7 - i] = tables.reverse[codon];
        }
        j += 8;
    }
    j
}

// No NCBI counterpart: reads LOSAT_X_TBNXLATESIMD once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_TBNXLATESIMD): whether a packed subject's frames are read with the
/// vector loop (AVX2 or the 128-bit loop, `x_vector_loop`; where neither runs the variable
/// changes nothing); a switch of the strict set, on unless it is `0`.
pub(crate) fn x_xlate_simd() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNXLATESIMD"))
}

// No NCBI counterpart: whether the CPU has AVX2; it does not change any value NCBI computes.
#[cfg(target_arch = "x86_64")]
fn x_avx2_available() -> bool {
    std::arch::is_x86_feature_detected!("avx2")
}

// No NCBI counterpart: reads LOSAT_X_TBNXLATE128 once; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNXLATE128): 0 = off, 1 = the 128-bit loop where the AVX2 loop does not
/// run (wasm32 simd128; aarch64; x86-64 with SSSE3 and SSE4.1 but without AVX2), 2 = the 128-bit
/// loop on any x86-64 CPU with SSSE3 and SSE4.1, AVX2 or not (diagnostic: the tests run it end to
/// end). A switch of the strict set, on unless it is `0`.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128"),
    target_arch = "aarch64"
))]
fn x_xlate128() -> usize {
    static ON: OnceLock<usize> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::value("LOSAT_X_TBNXLATE128", 1..=2, 1).unwrap_or(0))
}

/// EXPERIMENT (LOSAT_X_TBNXLATESIMD, LOSAT_X_TBNXLATE128): the loop that reads a phase's codons
/// before the word loop (`x_phase_words` and the tail).
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128"),
    target_arch = "aarch64"
))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum XVectorLoop {
    /// 32 codons a step (`x_phase_residues_avx2`, `x_phase_one_avx2`).
    #[cfg(target_arch = "x86_64")]
    Avx2,
    /// 16 codons a step, 64 on aarch64 (`x_phase_residues_w128`, `x_phase_one_w128`).
    W128,
    /// None: the word loop from the first codon.
    Words,
}

// No NCBI counterpart: chooses LOSAT's loop; every loop gives the same residues.
/// EXPERIMENT (LOSAT_X_TBNXLATE128): the vector loop for `simd` (LOSAT_X_TBNXLATESIMD) on this
/// CPU: AVX2 where the CPU has it (unless LOSAT_X_TBNXLATE128 is `2`), else the 128-bit loop where
/// LOSAT_X_TBNXLATE128 is on and the CPU has SSSE3 and SSE4.1 (always on wasm32 simd128 and
/// aarch64).
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128"),
    target_arch = "aarch64"
))]
fn x_vector_loop(simd: bool) -> XVectorLoop {
    if !simd {
        return XVectorLoop::Words;
    }
    let w128 = x_xlate128();
    #[cfg(target_arch = "x86_64")]
    {
        if w128 != 2 && x_avx2_available() {
            return XVectorLoop::Avx2;
        }
        if w128 != 0
            && std::arch::is_x86_feature_detected!("ssse3")
            && std::arch::is_x86_feature_detected!("sse4.1")
        {
            return XVectorLoop::W128;
        }
        XVectorLoop::Words
    }
    #[cfg(not(target_arch = "x86_64"))]
    if w128 != 0 {
        XVectorLoop::W128
    } else {
        XVectorLoop::Words
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596 (see
// `x_phase_words`)
// The same residues, 32 codons at a time: the 24 bytes after bit `2 * phase` (made from two
// loads one byte apart), each three bytes spread to four bytes and split into four six-bit
// codons (bits 18-23, 12-17, 6-11, 0-5 of the three bytes: the shuffle puts the bytes in two
// 16-bit halves and two multiplications move each field to its byte), and each table of 64
// residues read as four tables of 16 (`vpshufb`) chosen by bits 4 and 5 of the index. The minus
// residues are stored in reverse order. Same reads, same tables as the scalar loop.
/// EXPERIMENT (LOSAT_X_TBNXLATESIMD): [`x_phase_residues`] for the groups of 32 codons whose
/// bytes can be read with 29 bytes from the group's first; returns the codons done (a multiple
/// of 32).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn x_phase_residues_avx2(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    plus: &mut [u8],
    minus: &mut [u8],
) -> usize {
    use std::arch::x86_64::*;
    let table = |values: &[u8; 64], k: usize| {
        // SAFETY: 16 bytes of the 64.
        _mm256_broadcastsi128_si256(unsafe { _mm_loadu_si128(values.as_ptr().add(16 * k).cast()) })
    };
    let forward = [0, 1, 2, 3].map(|k| table(&tables.forward, k));
    let reverse = [0, 1, 2, 3].map(|k| table(&tables.reverse, k));
    let spread = _mm256_setr_epi8(
        1, 0, 2, 1, 4, 3, 5, 4, 7, 6, 8, 7, 10, 9, 11, 10, 1, 0, 2, 1, 4, 3, 5, 4, 7, 6, 8, 7, 10,
        9, 11, 10,
    );
    let backward = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );
    let left = _mm_cvtsi32_si128(2 * phase as i32);
    let right = _mm_cvtsi32_si128(8 - 2 * phase as i32);
    let keep_left = _mm256_set1_epi8((0xFFu8 << (2 * phase)) as i8);
    let keep_right = _mm256_set1_epi8(((1u16 << (2 * phase)) - 1) as u8 as i8);
    let look = |values: &[__m256i; 4], index: __m256i, bit4: __m256i, bit5: __m256i| {
        let low = _mm256_blendv_epi8(
            _mm256_shuffle_epi8(values[0], index),
            _mm256_shuffle_epi8(values[1], index),
            bit4,
        );
        let high = _mm256_blendv_epi8(
            _mm256_shuffle_epi8(values[2], index),
            _mm256_shuffle_epi8(values[3], index),
            bit4,
        );
        _mm256_blendv_epi8(low, high, bit5)
    };
    let mut j = 0;
    while j + 32 <= codons && 3 * j / 4 + 29 <= packed.len() {
        // SAFETY: bytes `3 * j / 4 ..+ 29` are in `packed` (checked above).
        let at = unsafe { packed.as_ptr().add(3 * j / 4) };
        let (bytes, next) = unsafe {
            (
                _mm256_loadu2_m128i(at.add(12).cast(), at.cast()),
                _mm256_loadu2_m128i(at.add(13).cast(), at.add(1).cast()),
            )
        };
        // byte k of each half: bits 2 * phase .. 2 * phase + 8 of bytes k, k + 1
        let shifted = _mm256_or_si256(
            _mm256_and_si256(_mm256_sll_epi16(bytes, left), keep_left),
            _mm256_and_si256(_mm256_srl_epi16(next, right), keep_right),
        );
        let spread = _mm256_shuffle_epi8(shifted, spread);
        let index = _mm256_or_si256(
            _mm256_mulhi_epu16(
                _mm256_and_si256(spread, _mm256_set1_epi32(0x0FC0_FC00)),
                _mm256_set1_epi32(0x0400_0040),
            ),
            _mm256_mullo_epi16(
                _mm256_and_si256(spread, _mm256_set1_epi32(0x003F_03F0)),
                _mm256_set1_epi32(0x0100_0010),
            ),
        );
        // bits 4 and 5 of each index in the byte's top bit (a 16-bit shift: the bit that
        // crosses into the next byte lands below its top bit)
        let bit4 = _mm256_slli_epi16(index, 3);
        let bit5 = _mm256_slli_epi16(index, 2);
        let plus_residues = look(&forward, index, bit4, bit5);
        let minus_residues = _mm256_permute4x64_epi64(
            _mm256_shuffle_epi8(look(&reverse, index, bit4, bit5), backward),
            0x4E,
        );
        // SAFETY: `plus[j..j + 32]` and `minus[codons - j - 32..codons - j]` lie in the slices
        // (`j + 32 <= codons`, their length).
        unsafe {
            _mm256_storeu_si256(plus.as_mut_ptr().add(j).cast(), plus_residues);
            _mm256_storeu_si256(
                minus.as_mut_ptr().add(codons - j - 32).cast(),
                minus_residues,
            );
        }
        j += 32;
    }
    j
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596 (see
// `x_phase_words`)
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): [`x_phase_residues`] for one strand: codon `j` at
/// `out[j]` (forward table) or, with `MINUS`, at `out[codons - 1 - j]` (reverse table). Returns
/// the codons the vector loop read.
pub(crate) fn x_phase_one<const MINUS: bool>(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    out: &mut [u8],
    simd: bool,
) -> usize {
    assert!(phase < 3 && out.len() == codons);
    let mut j = 0;
    #[cfg(target_arch = "x86_64")]
    match x_vector_loop(simd) {
        XVectorLoop::Avx2 => {
            // SAFETY: the CPU has AVX2; the bounds are checked inside.
            j = unsafe { x_phase_one_avx2::<MINUS>(packed, phase, codons, tables, out) };
        }
        XVectorLoop::W128 => {
            // SAFETY: the CPU has SSSE3 and SSE4.1; the bounds are checked inside.
            j = unsafe { x_phase_one_w128::<MINUS>(packed, phase, codons, tables, out) };
        }
        XVectorLoop::Words => {}
    }
    #[cfg(any(
        all(target_arch = "wasm32", target_feature = "simd128"),
        target_arch = "aarch64"
    ))]
    if x_vector_loop(simd) == XVectorLoop::W128 {
        // SAFETY: simd128 or NEON is part of the build; the bounds are checked inside.
        j = unsafe { x_phase_one_w128::<MINUS>(packed, phase, codons, tables, out) };
    }
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "wasm32", target_feature = "simd128"),
        target_arch = "aarch64"
    )))]
    let _ = simd;
    let vector = j;
    let table = if MINUS {
        &tables.reverse
    } else {
        &tables.forward
    };
    let shift = 58 - 2 * phase;
    while j + 8 <= codons && j / 8 * 6 + 8 <= packed.len() {
        let at = j / 8 * 6;
        let word = u64::from_be_bytes(packed[at..at + 8].try_into().unwrap());
        if MINUS {
            let out8: &mut [u8; 8] = (&mut out[codons - j - 8..codons - j]).try_into().unwrap();
            for i in 0..8 {
                out8[7 - i] = table[((word >> (shift - 6 * i)) & 63) as usize];
            }
        } else {
            let out8: &mut [u8; 8] = (&mut out[j..j + 8]).try_into().unwrap();
            for i in 0..8 {
                out8[i] = table[((word >> (shift - 6 * i)) & 63) as usize];
            }
        }
        j += 8;
    }
    for j in j..codons {
        let codon = x_packed_codon(packed, phase + 3 * j);
        if MINUS {
            out[codons - 1 - j] = table[codon];
        } else {
            out[j] = table[codon];
        }
    }
    vector
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596 (see
// `x_phase_residues_avx2`)
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): [`x_phase_residues_avx2`] for one strand; returns the
/// codons done (a multiple of 32).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn x_phase_one_avx2<const MINUS: bool>(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    out: &mut [u8],
) -> usize {
    use std::arch::x86_64::*;
    let values = if MINUS {
        &tables.reverse
    } else {
        &tables.forward
    };
    // SAFETY: 16 bytes of the 64.
    let table = |k: usize| {
        _mm256_broadcastsi128_si256(unsafe { _mm_loadu_si128(values.as_ptr().add(16 * k).cast()) })
    };
    let t = [table(0), table(1), table(2), table(3)];
    let spread = _mm256_setr_epi8(
        1, 0, 2, 1, 4, 3, 5, 4, 7, 6, 8, 7, 10, 9, 11, 10, 1, 0, 2, 1, 4, 3, 5, 4, 7, 6, 8, 7, 10,
        9, 11, 10,
    );
    let backward = _mm256_setr_epi8(
        15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6,
        5, 4, 3, 2, 1, 0,
    );
    let left = _mm_cvtsi32_si128(2 * phase as i32);
    let right = _mm_cvtsi32_si128(8 - 2 * phase as i32);
    let keep_left = _mm256_set1_epi8((0xFFu8 << (2 * phase)) as i8);
    let keep_right = _mm256_set1_epi8(((1u16 << (2 * phase)) - 1) as u8 as i8);
    let mut j = 0;
    while j + 32 <= codons && 3 * j / 4 + 29 <= packed.len() {
        // SAFETY: bytes `3 * j / 4 ..+ 29` are in `packed` (checked above).
        let at = unsafe { packed.as_ptr().add(3 * j / 4) };
        let (bytes, next) = unsafe {
            (
                _mm256_loadu2_m128i(at.add(12).cast(), at.cast()),
                _mm256_loadu2_m128i(at.add(13).cast(), at.add(1).cast()),
            )
        };
        // the codons of the group as in `x_phase_residues_avx2`
        let shifted = _mm256_or_si256(
            _mm256_and_si256(_mm256_sll_epi16(bytes, left), keep_left),
            _mm256_and_si256(_mm256_srl_epi16(next, right), keep_right),
        );
        let spread = _mm256_shuffle_epi8(shifted, spread);
        let index = _mm256_or_si256(
            _mm256_mulhi_epu16(
                _mm256_and_si256(spread, _mm256_set1_epi32(0x0FC0_FC00)),
                _mm256_set1_epi32(0x0400_0040),
            ),
            _mm256_mullo_epi16(
                _mm256_and_si256(spread, _mm256_set1_epi32(0x003F_03F0)),
                _mm256_set1_epi32(0x0100_0010),
            ),
        );
        let bit4 = _mm256_slli_epi16(index, 3);
        let bit5 = _mm256_slli_epi16(index, 2);
        let low = _mm256_blendv_epi8(
            _mm256_shuffle_epi8(t[0], index),
            _mm256_shuffle_epi8(t[1], index),
            bit4,
        );
        let high = _mm256_blendv_epi8(
            _mm256_shuffle_epi8(t[2], index),
            _mm256_shuffle_epi8(t[3], index),
            bit4,
        );
        let residues = _mm256_blendv_epi8(low, high, bit5);
        // SAFETY: `out[j..j + 32]` and `out[codons - j - 32..codons - j]` lie in `out`
        // (`j + 32 <= codons`, its length).
        unsafe {
            if MINUS {
                _mm256_storeu_si256(
                    out.as_mut_ptr().add(codons - j - 32).cast(),
                    _mm256_permute4x64_epi64(_mm256_shuffle_epi8(residues, backward), 0x4E),
                );
            } else {
                _mm256_storeu_si256(out.as_mut_ptr().add(j).cast(), residues);
            }
        }
        j += 32;
    }
    j
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596 (see
// `x_phase_words`)
// The loop of `x_phase_residues_avx2` with one 128-bit register: 16 codons a step, written once
// over the 128-bit layer of `utils/xdrop_simd.rs` for x86-64 (SSSE3 and SSE4.1) and wasm32
// (simd128), in the form V8 compiles to the fewest instructions. The loop starts at codon `phase`
// of the phase, the first whose first base is the first of a byte (base `4 * phase`, the first of
// byte `phase`), so that each step reads the 12 bytes from a byte with one load; codons
// `0..phase` are read one at a time. Each three bytes `b0 b1 b2` (four codons) are spread to the 16-bit halves `b0 b1` and
// `b1 b2`, the second moved up four bits by a multiplication, so that every half holds its two
// codons at bits 10-15 and 4-9 and two shifts give the residue index of every byte. Each table of
// 64 residues is read as four tables of 16 at the index minus 0, 16, 32 and 48: an index byte
// outside a table's 16 entries gives 0 (`pickz`, the rule of wasm32's `i8x16.swizzle`), so the
// four reads are or-ed. The constants are made once before the loop (`hoisted`): in a loop LLVM
// makes a wasm32 vector constant again at every use, which V8 builds with three or four
// instructions, and turns the multiplication by powers of two into shifts by lane, which wasm32
// lacks (eight lane moves). Same reads, same tables as the scalar loop.

// aarch64 has its own form of the two loops, under the same names.
#[cfg(target_arch = "aarch64")]
#[path = "x_packed_translate_neon.rs"]
mod neon;
#[cfg(target_arch = "aarch64")]
pub(crate) use neon::{x_phase_one_w128, x_phase_residues_w128};

/// EXPERIMENT (LOSAT_X_TBNXLATE128): the constants of the 128-bit loops, made once.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[derive(Clone, Copy)]
struct XW128 {
    /// The bytes `b1 b0 b2 b1` of every three bytes `b0 b1 b2`: the 16-bit halves `b0 b1`, `b1 b2`.
    spread: crate::utils::xdrop_simd::arch::V,
    /// 1 in the low 16-bit half of every 32-bit lane, 16 in the high one.
    up: crate::utils::xdrop_simd::arch::V,
    /// Bits 8-13 of every 16-bit half.
    high: crate::utils::xdrop_simd::arch::V,
    /// -16 in every byte: an index minus 16, 32, 48 is that of the second, third, fourth 16
    /// entries.
    minus16: crate::utils::xdrop_simd::arch::V,
    /// The byte order that reverses a register's 16 bytes.
    backward: crate::utils::xdrop_simd::arch::V,
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
impl XW128 {
    // No NCBI counterpart: the constants of LOSAT's vector loop; they are no value NCBI computes.
    /// The constants (each `hoisted`).
    #[inline(always)]
    unsafe fn new() -> Self {
        use crate::utils::xdrop_simd::arch::*;
        const SPREAD: [u8; 16] = [1, 0, 2, 1, 4, 3, 5, 4, 7, 6, 8, 7, 10, 9, 11, 10];
        const BACKWARD: [u8; 16] = [15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0];
        // SAFETY (the block): loads of the two 16-byte constants; register operations.
        unsafe {
            Self {
                spread: hoisted(load(SPREAD.as_ptr())),
                up: hoisted(splat_i32(0x0010_0001)),
                high: hoisted(splat16(0x3F00)),
                minus16: hoisted(splat8(-16)),
                backward: hoisted(load(BACKWARD.as_ptr())),
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:584-596 (see
    // `x_phase_words`)
    /// One step's residue indexes: the 16 codons of the 12 bytes from `at`, the first codon's
    /// first base the first of `at`'s byte (`at + 16` readable). Codon 0 of four (bytes `b0 b1
    /// b2`) is bits 10-15 of the low 16-bit half (`b0 b1`), codon 1 bits 4-9, codon 2 bits 10-15
    /// of the high half (`b1 b2`, moved up four bits), codon 3 bits 4-9.
    #[inline(always)]
    unsafe fn index(&self, at: *const u8) -> crate::utils::xdrop_simd::arch::V {
        use crate::utils::xdrop_simd::arch::*;
        // SAFETY (the block): the caller makes bytes `at ..+ 16` readable.
        unsafe {
            let halves = mullo16(pick(load(at), self.spread), self.up);
            or(shr16n(halves, 10), and(shl16n(halves, 4), self.high))
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:592,598,606,611,616,622,627,631 (see `x_phase_words`)
    /// Entry `index` (0..64) of the 64-byte table `table`, held as four registers of 16 entries,
    /// for every byte of `index`.
    #[inline(always)]
    unsafe fn look(
        &self,
        table: &[crate::utils::xdrop_simd::arch::V; 4],
        index: crate::utils::xdrop_simd::arch::V,
    ) -> crate::utils::xdrop_simd::arch::V {
        use crate::utils::xdrop_simd::arch::*;
        // SAFETY (the block): register operations of the build's 128-bit instructions.
        unsafe {
            let second = add8(index, self.minus16);
            let third = add8(second, self.minus16);
            let fourth = add8(third, self.minus16);
            or(
                or(pickz(table[0], index), pickz(table[1], second)),
                or(pickz(table[2], third), pickz(table[3], fourth)),
            )
        }
    }
}

/// EXPERIMENT (LOSAT_X_TBNXLATE128): the 16-entry quarters of a 64-residue codon table.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[inline(always)]
unsafe fn x_table_w128(values: &[u8; 64]) -> [crate::utils::xdrop_simd::arch::V; 4] {
    // SAFETY: bytes `16 * k ..+ 16` of the 64.
    [0, 1, 2, 3]
        .map(|k| unsafe { crate::utils::xdrop_simd::arch::load(values.as_ptr().add(16 * k)) })
}

// No NCBI counterpart: the bounds of LOSAT's vector loop; they are no value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNXLATE128): the steps of the 128-bit loops of a phase of `codons`
/// codons whose first base is base `phase` of `bytes` bytes: step `s` reads codons `phase + 16 *
/// s ..+ 16` from bytes `phase + 12 * s ..+ 16`.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[inline(always)]
fn x_steps_w128(bytes: usize, phase: usize, codons: usize) -> usize {
    let by_codons = codons.saturating_sub(phase) / 16;
    let by_bytes = bytes
        .checked_sub(phase + 16)
        .map_or(0, |spare| spare / 12 + 1);
    by_codons.min(by_bytes)
}

/// EXPERIMENT (LOSAT_X_TBNXLATE128): [`x_phase_residues`] for the codons of the groups of 16
/// codons from codon `phase` that can be read with 16 bytes from the group's first byte, and the
/// `phase` codons before them; returns `16 *` the groups (every codon below it is written; the
/// loop may also write the `phase` codons after it). The 128-bit form of
/// [`x_phase_residues_avx2`].
///
/// # Safety
/// On x86-64 the CPU has SSSE3 and SSE4.1.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "ssse3,sse4.1"))]
pub(crate) unsafe fn x_phase_residues_w128(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    plus: &mut [u8],
    minus: &mut [u8],
) -> usize {
    use crate::utils::xdrop_simd::arch::*;
    assert!(phase < 3 && plus.len() == codons && minus.len() == codons);
    let steps = x_steps_w128(packed.len(), phase, codons);
    // SAFETY (the block): step `s` reads `packed[phase + 12 * s ..+ 16]` and the 64-byte tables
    // and writes `plus[j ..+ 16]` and `minus[codons - j - 16 ..+ 16]` for `j = phase + 16 * s`
    // (`x_steps_w128`: `j + 16 <= codons`, their length).
    unsafe {
        let k = XW128::new();
        let forward = x_table_w128(&tables.forward);
        let reverse = x_table_w128(&tables.reverse);
        for step in 0..steps {
            let j = phase + 16 * step;
            let index = k.index(packed.as_ptr().add(phase + 12 * step));
            store(plus.as_mut_ptr().add(j), k.look(&forward, index));
            store(
                minus.as_mut_ptr().add(codons - j - 16),
                pick(k.look(&reverse, index), k.backward),
            );
        }
    }
    if steps > 0 {
        for j in 0..phase {
            let codon = x_packed_codon(packed, phase + 3 * j);
            plus[j] = tables.forward[codon];
            minus[codons - 1 - j] = tables.reverse[codon];
        }
    }
    16 * steps
}

/// EXPERIMENT (LOSAT_X_TBNXLATE128): [`x_phase_one`]'s vector loop with 16 codons a step, as
/// [`x_phase_residues_w128`] for one strand; returns `16 *` the groups. The 128-bit form of
/// [`x_phase_one_avx2`].
///
/// # Safety
/// On x86-64 the CPU has SSSE3 and SSE4.1.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "ssse3,sse4.1"))]
pub(crate) unsafe fn x_phase_one_w128<const MINUS: bool>(
    packed: &[u8],
    phase: usize,
    codons: usize,
    tables: &XCodonTables,
    out: &mut [u8],
) -> usize {
    use crate::utils::xdrop_simd::arch::*;
    assert!(phase < 3 && out.len() == codons);
    let values = if MINUS {
        &tables.reverse
    } else {
        &tables.forward
    };
    let steps = x_steps_w128(packed.len(), phase, codons);
    // SAFETY (the block): step `s` reads `packed[phase + 12 * s ..+ 16]` and the 64-byte table
    // and writes `out[j ..+ 16]` or `out[codons - j - 16 ..+ 16]` for `j = phase + 16 * s`
    // (`x_steps_w128`: `j + 16 <= codons`, its length).
    unsafe {
        let k = XW128::new();
        let table = x_table_w128(values);
        for step in 0..steps {
            let j = phase + 16 * step;
            let residues = k.look(&table, k.index(packed.as_ptr().add(phase + 12 * step)));
            if MINUS {
                store(
                    out.as_mut_ptr().add(codons - j - 16),
                    pick(residues, k.backward),
                );
            } else {
                store(out.as_mut_ptr().add(j), residues);
            }
        }
    }
    if steps > 0 {
        for j in 0..phase {
            let residue = values[x_packed_codon(packed, phase + 3 * j)];
            if MINUS {
                out[codons - 1 - j] = residue;
            } else {
                out[j] = residue;
            }
        }
    }
    16 * steps
}

#[cfg(test)]
#[path = "x_packed_translate_tests.rs"]
mod tests;
