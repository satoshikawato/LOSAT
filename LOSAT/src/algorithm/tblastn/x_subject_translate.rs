//! The six translated frames of a TBLASTN subject read from tables, as NCBI makes them from the
//! compressed subject (graduated 2026-10-22: `LOSAT_X_TBNXLATE` and `LOSAT_X_TBNXLATESHADOW` are
//! gone, this is the only translation).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1071-1074,1080-1090
//! The preliminary search reads the subject in ncbi2na, so `BLAST_GetAllTranslations` takes this
//! branch: one table of 64 residues per strand and one table read per codon. The subject is turned
//! into ncbi2na in one pass and the frames are read from the two tables. The tables are filled
//! from `GeneticCode::get` and `aa_char_to_ncbistdaa`, so every residue is the one the letter-wise
//! translation of `tblastx::translation::generate_frames` gives; the ambiguous letters draw from
//! the same generator with the same seed in the same order (`resolve_local_subject_ncbi2na`, kept in
//! this module's tests as the reference).
//!
//! A packed subject (`LOSAT_X_TBNSTORE`, every `-db` sequence) is translated from its packed
//! bytes (`x_packed_frames_with`, with the kernel that TBLASTX's subjects share,
//! `tblastx::x_packed_translate`), 32 codons of a phase at a time with AVX2 (`LOSAT_X_TBNXLATESIMD`,
//! in the strict set: on unless it is `0`), 16 at a time with 128 bits where AVX2 does not run
//! (`LOSAT_X_TBNXLATE128`: wasm32 simd128, and x86-64 with SSSE3 and SSE4.1; written in the form
//! V8 compiles to the fewest instructions, `XW128`; on aarch64 64 at a time), elsewhere eight at a
//! time from one word.
//! With `LOSAT_X_STATS` set, `main` prints `[X_STATS] TBNXLATESIMD codons_vector= codons_scalar=`
//! at exit, when a packed subject was translated.
//!
//! A long packed subject (more residues than the 1.5 MiB buffer a thread keeps, from 786,429 bases
//! on, `x_units_translate`) whose plan is made for its use alone (the search keeps no plan of it:
//! fewer than four query batches, or a plan over the limit of kept plans, `XSubjectSide::keeps`)
//! gets a plan without residues (`x_packed_lean_plan`;
//! `LOSAT_X_TBNUNITXLATE`, in the strict set: on unless it is `0`): its frames have their lengths
//! only, and each (frame, chunk) unit translates the residues it reads into a buffer the threads
//! of a query batch share (`x_unit_residues`; `search_gapped::XUnitResiduesPool`, freed at the
//! end of the batch's preliminary stage), one strand of one phase from the packed bytes, by the
//! same tables and loops (the vector loop, else eight from one word; counted in `[X_STATS]
//! TBNXLATESIMD`). With `LOSAT_X_STATS` set, `main` prints `[X_STATS] TBNUNITXLATE plans= units=
//! residues= buffers= freed=` when a plan without residues was made.

use super::search_seed::{XFrame, XFrames, XPlanBuffers, XPlanHome, XSubjectPlan, XUnit};
use crate::algorithm::common::translated_chunks::{
    translated_chunk_scan_ranges, translated_db_mask_chunks, TranslatedChunk,
};
use crate::algorithm::common::x_db_stream::x_frames_pooled;
use crate::algorithm::tblastx::constants::SENTINEL_BYTE;
use crate::algorithm::tblastx::x_packed_translate::{
    x_codon_index, x_codon_tables, x_count_codons, x_phase_one, x_phase_residues, x_xlate_simd,
    XCodonTables,
};
use crate::core::blast_encoding::iupacna_to_ncbi4na;
use crate::utils::random_gen::NcbiRandom;
use anyhow::{bail, Result};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

// No NCBI counterpart: counters for LOSAT_X_STATS; they do not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): the plans without residues, the units that translated their
/// residues, those residues, the units' buffers made and those freed (with LOSAT_X_STATS).
static UNIT_RESIDUES: [AtomicU64; 5] = [const { AtomicU64::new(0) }; 5];

// No NCBI counterpart: reads LOSAT_X_STATS once; it does not change any value NCBI computes.
fn x_stats() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_X_STATS").is_some())
}

/// The summary line (printed by `main` at exit) with LOSAT_X_STATS: the units that translated their
/// residues.
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let [plans, units, residues, buffers, freed] = UNIT_RESIDUES
            .each_ref()
            .map(|count| count.load(Ordering::Relaxed));
        if plans > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] TBNUNITXLATE plans={plans} units={units} residues={residues} buffers={buffers} freed={freed}"
            );
        }
    }
}

// No NCBI counterpart: the two marks of `x_letter_table` below, which joins LOSAT's read of a
// letter to NCBI's `ctable` read; they are no value NCBI computes.
/// Entry of `x_letter_table` for a byte that is no subject letter.
const X_NOT_A_LETTER: u8 = 0xFF;
/// Flag of an entry of `x_letter_table` that holds the ncbi4na value of a gap or an ambiguous
/// letter.
const X_AMBIGUOUS: u8 = 0x10;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:424-425,441-445
// NCBI reads the ncbi2na value of an unambiguous ncbi4na value from `ctable`. This table joins
// that read to the one that precedes it in LOSAT, letter to ncbi4na: per byte, the ncbi2na
// value of `A`, `C`, `G`, `T` (either case), the flagged ncbi4na value of a gap or an ambiguous
// letter, or `X_NOT_A_LETTER`. It is filled from the reference path's own
// `iupacna_to_ncbi4na`, with the reference path's rule for `U`.
/// What a subject byte is, in one read.
fn x_letter_table() -> &'static [u8; 256] {
    static TABLE: OnceLock<[u8; 256]> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut table = [X_NOT_A_LETTER; 256];
        for byte in 0..=u8::MAX {
            // TBLASTN reads the IUPAC letters without `U`.
            let ncbi4na = iupacna_to_ncbi4na(byte).filter(|_| !byte.eq_ignore_ascii_case(&b'U'));
            if let Some(mask) = ncbi4na {
                table[byte as usize] = match mask {
                    1 => 0,
                    2 => 1,
                    4 => 2,
                    8 => 3,
                    _ => X_AMBIGUOUS | mask,
                };
            }
        }
        table
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:448-455,461-475
// One draw per gap or ambiguous letter: two bits of it for a gap or `N`, otherwise the set bit
// of the ncbi4na value that the draw picks.
/// The ncbi2na value drawn for a gap or an ambiguous letter
/// with the ncbi4na value `mask`.
fn x_draw_base(mask: u8, random: &mut NcbiRandom) -> u8 {
    if mask == 0 || mask == 0x0F {
        return (random.get_rand() & 0x3) as u8;
    }
    let mut pick = random.get_rand() % mask.count_ones();
    for bit in 0..4u8 {
        if mask & (1 << bit) == 0 {
            continue;
        }
        if pick == 0 {
            return bit;
        }
        pick -= 1;
    }
    0
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-445
// The subject in ncbi2na, one value per byte, in one pass over its letters. The generator is
// seeded with the length of the subject (a `CRandom` named `random`, from `base_length`), and is made when the
// first gap or ambiguous letter asks for a draw: its values depend on the seed and on the
// number of draws before, not on when it is made. The length check and the error of a byte
// that is no subject letter are those of `resolve_local_subject_ncbi2na`. That function checks
// every letter before its first draw; this loop may have drawn for the letters before the
// byte it stops at. The error is the same one, for the first such byte of the subject, and
// the draws made before it are dropped with the generator, which belongs to this call.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:428-473 resolves the ambiguities during
// the ncbi2na encoding; c++/src/algo/blast/api/blast_setup_cxx.cpp:742-745,830-853 keeps the
// ncbi4na sequence for the later reevaluation.
/// `resolve_local_subject_ncbi2na` as ncbi2na values (0 A, 1 C,
/// 2 G, 3 T) instead of letters.
fn x_subject_ncbi2na(subject: &[u8]) -> Result<Vec<u8>> {
    let length = u32::try_from(subject.len())?;
    let table = x_letter_table();
    let mut random = None;
    let mut ncbi2na = vec![0u8; subject.len()];
    for (code, &letter) in ncbi2na.iter_mut().zip(subject) {
        let entry = table[letter as usize];
        if entry < 4 {
            *code = entry;
        } else if entry == X_NOT_A_LETTER {
            bail!(
                "TBLASTN subject base '{}' is not implemented",
                letter as char
            );
        } else {
            let random = random.get_or_insert_with(|| NcbiRandom::new(length));
            *code = x_draw_base(entry & 0x0F, random);
        }
    }
    Ok(ncbi2na)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:521-526,800-802
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:544-547,704-707
// `BLAST_TranslateCompressedSequence` once per frame: a sentinel, one table read per codon, a
// sentinel. A plus frame reads the codons from its first base on; a minus frame reads the
// reverse-complement table from the last base of the frame back. NCBI takes the six bits of a
// codon out of the packed bytes; here the three values are separate bytes. The frames, their
// order and every field are those of `tblastx::translation::generate_frames` on the resolved
// subject and its reverse complement: frame `i + 1` holds the codons of `seq[i..]`, frame
// `-(i + 1)` those of the reverse complement of `seq` from index `i`, which are the plus-strand triplets of
// `seq[..len - i]` counted from its end.
/// The residues of the frames `generate_frames` gives, made from ncbi2na values and the codon
/// tables into `parts`, the bytes of `frames` (`XPlanBuffers::parts`).
fn x_generate_frames(
    ncbi2na: &[u8],
    tables: &XCodonTables,
    frames: &XFrames,
    parts: [&mut [u8]; 6],
) {
    for (frame, out) in frames.iter().zip(parts) {
        let i = usize::from(frame.frame.unsigned_abs()) - 1;
        out[0] = SENTINEL_BYTE;
        out[frame.aa_len + 1] = SENTINEL_BYTE;
        let out = &mut out[1..=frame.aa_len];
        if frame.frame > 0 {
            for (residue, codon) in out.iter_mut().zip(ncbi2na[i..].chunks_exact(3)) {
                *residue = tables.forward[x_codon_index(codon)];
            }
        } else {
            let codons = ncbi2na[..ncbi2na.len() - i].rchunks_exact(3);
            for (residue, codon) in out.iter_mut().zip(codons) {
                *residue = tables.reverse[x_codon_index(codon)];
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
// The subject plan as `x_scan_plan` makes it, with the frames from the tables. The chunks and
// scan ranges of the frames come from the same function as there
// (`translated_chunk_scan_ranges`), in the same order.
/// The plan of one subject from the tables, for `home` (`x_plan_buffers`).
fn x_table_plan(
    subject: &[u8],
    db_gencode: u8,
    mask_lowercase: bool,
    home: &XPlanHome,
) -> Result<XSubjectPlan> {
    let tables = x_codon_tables(db_gencode)?;
    let ncbi2na = x_subject_ncbi2na(subject)?;
    let frames = XFrames::of(subject.len());
    // A long subject's frames have their own size, as every new one of this translation.
    let mut buffers = x_plan_buffers(home, &frames, |length| home.buffer(length));
    x_generate_frames(&ncbi2na, tables, &frames, buffers.parts(&frames));
    if mask_lowercase && subject.iter().any(u8::is_ascii_lowercase) {
        let negative_first_length = frames.negative_first_length();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500:
        // SUBJECT_SPLIT_NO_RANGE skips WordFinder for this chunk.
        buffers.set_masked_units(&frames, |frame| {
            translated_chunk_scan_ranges(
                subject,
                frame.frame,
                frame.aa_len,
                negative_first_length,
                mask_lowercase,
            )
        })?;
    } else {
        buffers.set_unmasked_units(&frames);
    }
    Ok(XSubjectPlan {
        own: matches!(home, XPlanHome::Once),
        frames,
        buffers,
    })
}

// No NCBI counterpart: the comparison of two plans of one subject for the tests; it does not
// change any value NCBI computes.
/// What differs between two plans of one subject, `None` when nothing does.
#[cfg(test)]
pub(super) fn x_plan_fields_difference(
    tables: &XSubjectPlan,
    reference: &XSubjectPlan,
) -> Option<String> {
    // Every field by name, so that a field added to a plan has to be compared here. `own` says only
    // where the buffers go.
    let XSubjectPlan {
        frames,
        buffers:
            XPlanBuffers {
                residues: _,
                long: _,
                units,
            },
        own: _,
    } = tables;
    let theirs = &reference.buffers;
    if **frames != *reference.frames {
        return Some(format!(
            "frames {:?} for the reference's {:?}",
            &**frames, &*reference.frames
        ));
    }
    for (index, frame) in frames.iter().enumerate() {
        let (ours, theirs) = (tables.aa_seq(index), reference.aa_seq(index));
        if ours != theirs {
            let at = std::iter::zip(ours, theirs)
                .position(|(ours, theirs)| ours != theirs)
                .unwrap_or_else(|| ours.len().min(theirs.len()));
            return Some(format!(
                "the translation differs at byte {} (lengths {} and {}, {frame:?})",
                frame.start + at,
                ours.len(),
                theirs.len(),
            ));
        }
    }
    (*units != theirs.units).then(|| "the units of the frames differ".to_string())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
// The translation of one subject is made from the tables (`x_table_plan`).
/// The plan of one subject.
pub(super) fn x_subject_plan(
    subject: &[u8],
    db_gencode: u8,
    mask_lowercase: bool,
    home: &XPlanHome,
) -> Result<Arc<XSubjectPlan>> {
    x_table_plan(subject, db_gencode, mask_lowercase, home).map(Arc::new)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1058,1063-1064
// NCBI holds the six frames of a subject in one buffer of about two bytes per base, which glibc
// maps for a chromosome and unmaps when NCBI frees it. Here a long subject's frames are an
// allocation each, of a third of a byte per base (`X_JOINED_BYTES`). glibc maps an allocation of
// at least its mmap threshold, but it raises the threshold to the size of each mapped block
// that is freed (up to 32 MiB), so after the first chromosome the frames of the next ones
// (13 to 26 MB each on the zebrafish genome) come from a thread's arena, and the freed frames
// stay resident there (zebrafish genome, 61 proteins, 8 threads: 1,612 MiB, 1,366 MiB with a
// fixed threshold). A frame of at least `X_MAPPED_FRAME` bytes is given a capacity above that
// ceiling, so that it is always mapped and returned when dropped; the pages beyond its length
// are never touched and are not resident. Other allocators return large blocks on their own.
/// EXPERIMENT (LOSAT_X_TBNSTORE): the bytes from which a frame is mapped (Linux with glibc).
const X_MAPPED_FRAME: usize = 1 << 20;

/// EXPERIMENT (LOSAT_X_TBNSTORE): the capacity of a frame of `length` bytes (see
/// `X_MAPPED_FRAME`).
fn x_frame_capacity(length: usize) -> usize {
    if cfg!(all(target_os = "linux", target_env = "gnu")) && length >= X_MAPPED_FRAME {
        // glibc's largest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MAX on 64-bit), and
        // one page more
        length.max((32 << 20) + 4096)
    } else {
        length
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:627-631
// NCBI allocates a subject's translation buffer (`BLAST_GetAllTranslations`) and frees it after
// the subject. No NCBI counterpart for the reuse (graduated 2026-10-27; the switch was
// `LOSAT_X_TBNFRAMEREUSE`): a thread gives the buffers of a dropped plan made for one use to its
// next such plan. The values written are the same.
/// The most bytes of residues that lie in one buffer (a subject of 786 kb), which a thread keeps
/// for its next plan. A longer subject's frames have a buffer each, which fit the free space of the
/// heap where one block of all six does not, and are freed with their plan.
const X_JOINED_BYTES: usize = 1536 << 10;

/// The longest subject, in bases, whose residues fit `X_JOINED_BYTES`: the six frames of `length`
/// bases, 5 or more, take `2 * length + 8` bytes (`XFrames::residue_bytes`).
const X_JOINED_BASES: usize = (X_JOINED_BYTES - 8) / 2;

thread_local! {
    /// The buffers this thread keeps between the subject plans it makes for one use.
    static X_KEPT_BUFFERS: std::cell::Cell<XPlanBuffers> =
        const { std::cell::Cell::new(XPlanBuffers::EMPTY) };
}

/// Frees the buffers this thread keeps for its next plan, at the end of its loop over the chunks
/// of the subject flow (`x_oid_flow::x_loop_free`, LOSAT_X_TBNLOOPFREE).
#[cfg(feature = "parallel")]
pub(super) fn x_free_kept_buffers() {
    drop(X_KEPT_BUFFERS.try_with(std::cell::Cell::take));
}

/// The capacity of the residue buffer this thread keeps for its next plan.
#[cfg(test)]
pub(super) fn x_kept_residues() -> usize {
    let buffers = X_KEPT_BUFFERS.take();
    let capacity = buffers.residues.capacity();
    X_KEPT_BUFFERS.set(buffers);
    capacity
}

/// The buffers of a plan of `frames`, whose bytes the caller writes, every one of them
/// (`XPlanBuffers::parts`). A plan for one use takes those this thread kept, their bytes not
/// cleared; a plan a search keeps has its home's (`XPlanHome::buffer`). Up to `X_JOINED_BYTES` the
/// frames share one buffer: a kept plan's is of their own size, and a thread's of the next power of
/// two, at most `X_JOINED_BYTES`. Beyond, each frame has its own, which `long_frame` gives for its
/// length.
fn x_plan_buffers(
    home: &XPlanHome,
    frames: &XFrames,
    long_frame: impl Fn(usize) -> Vec<u8>,
) -> XPlanBuffers {
    let once = matches!(home, XPlanHome::Once);
    let mut buffers = if once {
        X_KEPT_BUFFERS.take()
    } else {
        XPlanBuffers::EMPTY
    };
    let length = frames.residue_bytes();
    let residues = &mut buffers.residues;
    if length > X_JOINED_BYTES {
        residues.clear();
        let frames = frames.iter().map(|frame| long_frame(frame.aa_len + 2));
        buffers.long.extend(frames);
        return buffers;
    }
    if !once {
        *residues = home.buffer(length);
        return buffers;
    }
    if residues.capacity() < length {
        // A thread's buffer grows to a power of two: one that grew to the length of each longer plan
        // can leave holes in the heap. The bytes beyond its plans are not touched.
        residues.clear();
        residues.reserve_exact(length.next_power_of_two().min(X_JOINED_BYTES));
    }
    residues.resize(length, 0);
    buffers
}

/// The bytes from which a buffer of a plan of a ring that replaces its pages is mapped and used again
/// (`XPageSpares`): the size from which glibc maps a block until the free of a mapped one raises its
/// threshold (`DEFAULT_MMAP_THRESHOLD`).
const X_MAPPED_KEPT: usize = 128 << 10;

/// The large buffers of the page that a page of a ring replaced (`search_seed::TranslationPages`),
/// for the plans of the new page, with 64-bit glibc: one buffer for all frames, or a frame below
/// `X_MAPPED_FRAME`, of `X_MAPPED_KEPT` bytes or more. They are mapped whatever glibc's threshold
/// is by then: from the heap, a replaced page's buffers can leave holes that stay resident. A
/// mapping that is freed and made again has every page made and cleared again, so each plan of the
/// new page takes the waiting buffer nearest in size and grows or shrinks it in place to its own
/// (`mremap`: the pages it has stay resident). The waiting buffers and the plans the new page has
/// are together never more bytes than the plans of the page it replaced, or than its own, and what
/// still waits is freed when a reader leaves the page.
#[derive(Default)]
pub(super) struct XPageSpares(std::sync::Mutex<XSpareBuffers>);

#[derive(Default)]
struct XSpareBuffers {
    idle: Vec<Vec<u8>>,
    /// Residue bytes of the plans of the replaced page.
    replaced: usize,
    /// Residue bytes of the plans made in this page.
    made: usize,
}

// No NCBI counterpart: where the buffers of kept plans come from; no value NCBI computes changes.
impl XPageSpares {
    fn lock(&self) -> std::sync::MutexGuard<'_, XSpareBuffers> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// Takes the large buffers of `plans`, those of the replaced page.
    pub(super) fn fill(&self, plans: impl Iterator<Item = XSubjectPlan>) {
        let (mut idle, mut replaced) = (Vec::new(), 0);
        for mut plan in plans {
            replaced += plan.frames.residue_bytes();
            let buffers = &mut plan.buffers;
            let frames = buffers.long.iter_mut();
            let large = std::iter::once(&mut buffers.residues)
                .chain(frames.filter(|frame| frame.len() < X_MAPPED_FRAME))
                .filter(|buffer| buffer.len() >= X_MAPPED_KEPT);
            idle.extend(large.map(std::mem::take));
        }
        let mut spares = self.lock();
        spares.replaced = replaced;
        let old = std::mem::replace(&mut spares.idle, idle);
        let freed = spares.excess();
        drop(spares);
        drop((old, freed));
    }

    /// Counts `length` bytes of a plan made in this page, and with `take` gives the waiting buffer
    /// nearest in size for them, if there is one.
    fn count(&self, length: usize, take: bool) -> Option<Vec<u8>> {
        let mut spares = self.lock();
        spares.made += length;
        let near = (0..spares.idle.len())
            .filter(|_| take)
            .min_by_key(|&index| spares.idle[index].len().abs_diff(length))
            .map(|index| spares.idle.swap_remove(index));
        let freed = spares.excess();
        // The buffers are freed without the lock.
        drop(spares);
        drop(freed);
        near
    }

    /// Frees the buffers that still wait.
    pub(super) fn free(&self) {
        let idle = std::mem::take(&mut self.lock().idle);
        drop(idle);
    }

    /// The bytes waiting, for tests.
    #[cfg(test)]
    pub(super) fn waiting(&self) -> usize {
        self.lock().waiting()
    }
}

// No NCBI counterpart: see `XPageSpares`.
impl XSpareBuffers {
    fn waiting(&self) -> usize {
        self.idle.iter().map(Vec::len).sum()
    }

    /// Takes out the buffers for which the plans made in the page have left no room.
    fn excess(&mut self) -> Vec<Vec<u8>> {
        let mut waiting = self.waiting();
        let mut kept = self.idle.len();
        while kept > 0 && waiting + self.made > self.replaced {
            kept -= 1;
            waiting -= self.idle[kept].len();
        }
        self.idle.split_off(kept)
    }
}

// No NCBI counterpart: see `XPageSpares`.
impl XPlanHome {
    /// The home of a page's plans in a ring that replaces its pages, where large buffers are mapped
    /// (`X_MAPPED_ALLOCATOR`).
    pub(super) fn of_page() -> Self {
        if crate::utils::x_mapped::X_MAPPED_ALLOCATOR {
            Self::Page(XPageSpares::default())
        } else {
            Self::Search
        }
    }

    /// A buffer of `length` bytes and that capacity for a kept plan, zeros or bytes the caller
    /// writes over.
    fn buffer(&self, length: usize) -> Vec<u8> {
        let Self::Page(spares) = self else {
            return vec![0; length];
        };
        let large = length >= X_MAPPED_KEPT;
        let Some(mut buffer) = spares.count(length, large) else {
            return if large {
                x_mapped_buffer(length)
            } else {
                vec![0; length]
            };
        };
        buffer.truncate(length);
        buffer.shrink_to(length);
        buffer.reserve_exact(length - buffer.len());
        buffer.resize(length, 0);
        buffer
    }
}

/// A new mapped buffer of `length` bytes, which the caller writes, of that size (64-bit glibc,
/// unless an arena has a free chunk above its ceiling). It is reserved above the ceiling
/// (`x_unthresholded_capacity`) and shrunk in place to its size before a byte is written, and its
/// pages are asked for in one call (`x_fill_new`); its free can raise the threshold to that size,
/// as any mapped block's does. Where the address space has no room for the reservation (`ulimit
/// -v`) it is a plain buffer.
fn x_mapped_buffer(length: usize) -> Vec<u8> {
    let mut buffer = Vec::new();
    let room = crate::utils::x_mapped::x_unthresholded_capacity(length, 1);
    if buffer.try_reserve_exact(room).is_err() {
        return vec![0; length];
    }
    buffer.shrink_to(length);
    crate::utils::x_mapped::x_fill_new(&mut buffer, length);
    buffer
}

/// The buffer of a frame of `length` bytes of a long packed subject: a new one of `x_frame_capacity`.
/// While a `-db` stream is open, a frame of `X_MAPPED_FRAME` bytes or more is an idle buffer of
/// `utils::x_mapped::X_BYTES` that touched at most twice its bytes, if it holds one (its pages
/// resident).
fn x_frame_buffer(length: usize) -> Vec<u8> {
    let idle = if length >= X_MAPPED_FRAME && x_frames_pooled() {
        crate::utils::x_mapped::X_BYTES.x_take_near(length)
    } else {
        None
    };
    let mut frame = idle.unwrap_or_else(|| Vec::with_capacity(x_frame_capacity(length)));
    frame.resize(length, 0);
    frame
}

/// Takes the buffers of a dropped plan: those of a plan for one use (`own`) stay with this thread
/// for its next `x_plan_buffers`, but for a long subject's frames and a list of units of more than
/// `X_JOINED_BYTES`. While a `-db` stream is open, frames of `X_MAPPED_FRAME` bytes or more go to
/// `utils::x_mapped::X_BYTES` (which frees the idle buffers beyond its bound). The rest is freed.
pub(super) fn x_drop_buffers(mut buffers: XPlanBuffers, own: bool) {
    for mut frame in buffers.long.drain(..) {
        if frame.capacity() >= X_MAPPED_FRAME && x_frames_pooled() {
            crate::utils::x_mapped::X_BYTES.give(&mut frame);
        }
    }
    if own {
        // The scan ranges of masked units go now.
        buffers.units.clear();
        if buffers.units.capacity() * std::mem::size_of::<XUnit>() > X_JOINED_BYTES {
            buffers.units = Vec::new();
        }
        // A thread that is ending keeps nothing.
        let _ = X_KEPT_BUFFERS.try_with(|kept| kept.set(buffers));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1080-1090
// NCBI translates the six frames from the packed subject, holding nothing but the frames.
// `x_generate_frames` on the ncbi2na values of the store, read from the packed bytes: the codon
// that starts at base `p` is residue `p / 3` of frame `p % 3 + 1`, and, read on the minus strand,
// residue `q / 3` of frame `-(q % 3 + 1)` where `q = length - 3 - p` (the codons of
// `seq[..length - i]` counted from its end). So the codons of one phase (`p % 3`) fill one plus
// frame forward and one minus frame backward, and every residue is the one `x_generate_frames`
// puts there.
/// EXPERIMENT (LOSAT_X_TBNSTORE / LOSAT_X_TBNXLATESIMD): `x_generate_frames` of a packed subject's
/// codes, from its packed bytes (`PackedNucleotide::packed`) and its length `seq_len`, with the
/// vector loop when `simd` (and the CPU has it), into `parts`, the bytes of `frames`.
fn x_packed_frames_with(
    packed: &[u8],
    seq_len: usize,
    tables: &XCodonTables,
    simd: bool,
    frames: &XFrames,
    mut parts: [&mut [u8]; 6],
) {
    for (frame, part) in frames.iter().zip(&mut parts) {
        part[0] = SENTINEL_BYTE;
        part[frame.aa_len + 1] = SENTINEL_BYTE;
    }
    // x_phase_residues writes every residue (positions 1 to aa_len) of the frames.
    let (forward, reverse) = parts[..frames.len()].split_at_mut(frames.len() / 2);
    // codons read by the vector loop, and in all (for `[X_STATS] TBNXLATESIMD`)
    let (mut vector, mut all) = (0, 0);
    for (phase, plus) in forward.iter_mut().enumerate() {
        // the codons at `phase`, `phase + 3`, ...: residues 1.. of plus frame `phase + 1` and,
        // from the last one down, of minus frame `-(r + 1)`, which has as many
        let codons = (seq_len - phase) / 3;
        let plus = &mut plus[1..=codons];
        let minus = &mut reverse[(seq_len - phase) % 3][1..=codons];
        vector += x_phase_residues(packed, phase, codons, tables, plus, minus, simd);
        all += codons;
    }
    x_count_codons(vector, all);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
// The plan of a packed subject as `x_table_plan` makes it from the subject's letters. Only a
// stage that does not read the case of the letters, or a subject without lower-case letters,
// takes the store (`-lcase_masking` gives the letters of the others), so every frame has one unit
// per chunk with one range, as without lowercase masking.
/// EXPERIMENT (LOSAT_X_TBNSTORE): the plan of one packed subject, from its codes.
fn x_packed_plan(
    store: &crate::sequence::packed_subject::PackedNucleotide,
    db_gencode: u8,
    home: &XPlanHome,
) -> Result<XSubjectPlan> {
    x_bytes_plan(store.packed(), store.len(), db_gencode, None, home)
}

/// The database masking of a subject's plan (`-db_soft_mask`, `-db_hard_mask`; series NP, M4b
/// PR 2): the sequence's ranges in bases (`XDbStream::mask_ranges`, the complement of its stored
/// masks) and whether the masking is hard.
#[derive(Clone, Copy)]
pub(super) struct XDbMaskRanges<'r> {
    pub(super) ranges: &'r [(i32, i32)],
    pub(super) hard: bool,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-830
// In a masked search the frames' ranges are mapped from the sequence's ranges in bases, once per
// strand, and each frame's chunks and scan ranges follow from them as for a protein subject
// (`translated_db_mask_chunks`).
/// EXPERIMENT (LOSAT_X_TBNSTORE): [`x_packed_plan`] of a subject's packed bytes and length, with
/// the units of its database masking `db_mask` (`None`: a search without the options), for `home`
/// (`x_plan_buffers`).
fn x_bytes_plan(
    packed: &[u8],
    length: usize,
    db_gencode: u8,
    db_mask: Option<XDbMaskRanges<'_>>,
    home: &XPlanHome,
) -> Result<XSubjectPlan> {
    let tables = x_codon_tables(db_gencode)?;
    let frames = XFrames::of(length);
    let mut buffers = x_plan_buffers(home, &frames, |length| {
        if !matches!(home, XPlanHome::Once) && length < X_MAPPED_FRAME {
            return home.buffer(length);
        }
        if let XPlanHome::Page(spares) = home {
            spares.count(length, false);
        }
        x_frame_buffer(length)
    });
    x_packed_frames_with(
        packed,
        length,
        tables,
        x_xlate_simd(),
        &frames,
        buffers.parts(&frames),
    );
    match db_mask {
        // Without lowercase masking the units read no letter of the subject.
        None => buffers.set_unmasked_units(&frames),
        Some(mask) => {
            let negative_first_length = frames.negative_first_length();
            let mut split = crate::core::subject_split::HardSplitState::default();
            buffers.set_masked_units(&frames, |frame| {
                translated_db_mask_chunks(
                    mask.ranges,
                    mask.hard,
                    frame.frame,
                    frame.aa_len,
                    negative_first_length,
                    &mut split,
                )
            })?;
        }
    }
    super::x_subject_store::x_count_packed_plan();
    Ok(XSubjectPlan {
        own: matches!(home, XPlanHome::Once),
        frames,
        buffers,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775
// A packed subject is translated from its codes (`x_packed_plan`).
/// EXPERIMENT (LOSAT_X_TBNSTORE): the plan of one packed subject.
pub(super) fn x_packed_subject_plan(
    store: &crate::sequence::packed_subject::PackedNucleotide,
    db_gencode: u8,
    home: &XPlanHome,
) -> Result<Arc<XSubjectPlan>> {
    x_packed_plan(store, db_gencode, home).map(Arc::new)
}

/// [`x_packed_subject_plan`] of a database sequence's packed
/// bytes and length, read in a block of the sequence file (`XDbStream::with_block`), without its
/// store: the plan reads nothing else of a packed subject.
pub(super) fn x_packed_bytes_plan(
    packed: &[u8],
    length: usize,
    db_gencode: u8,
    db_mask: Option<XDbMaskRanges<'_>>,
    home: &XPlanHome,
) -> Result<Arc<XSubjectPlan>> {
    x_bytes_plan(packed, length, db_gencode, db_mask, home).map(Arc::new)
}

// No NCBI counterpart: reads LOSAT_X_TBNUNITXLATE once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): whether the units of a long packed subject translate their
/// own residues (`x_packed_lean_plan`, `x_unit_residues`) instead of reading the frames of the
/// plan. A switch of the strict set (`utils/xswitch.rs`), on unless it is `0`.
fn x_units_on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBNUNITXLATE"))
}

// No NCBI counterpart for the rule: NCBI translates the six frames of every subject into one
// buffer (blast_engine.c:772-775). A thread keeps one buffer of up to `X_JOINED_BYTES` for the plans
// it makes for one use, and a plan that fits is translated whole into it, both strands of a phase in
// one pass. A longer plan would have a buffer per frame, all six filled by one thread before the
// units of the subject start and held until the last unit ends (one protein, `-db`, 16 threads: two
// thirds of the peak memory on 30 sequences of 1.5 to 3.1 Mb; 5.2 GiB at most on the human genome,
// most of it the frames of the chromosomes searched at the same time). A unit reads its chunk and
// nothing else.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): whether the plan of a packed subject of `length` bases
/// made for its use alone (a search that keeps no plan of it: no `XSubjectSide`, or one whose
/// limit of kept plans refuses it, `XSubjectSide::keeps`) is made
/// without residues (`x_packed_lean_plan`): with the switch, when its residues do not fit the one
/// buffer a thread keeps (`X_JOINED_BASES`: from 786,429 bases on).
pub(super) fn x_units_translate(length: usize) -> bool {
    x_units_on() && length > X_JOINED_BASES
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:772-775,805-812
// The frames and units of `x_packed_plan`, without residues: a frame's length is that of the
// frame `x_packed_frames_with` makes, `(length - i) / 3` for frames `i + 1` and `-(i + 1)`, and the
// units follow from the lengths alone (no lowercase masking).
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): the plan of one packed subject whose frames have an empty
/// `XSubjectPlan::aa_seq`; each unit makes its residues with `x_unit_residues`.
pub(super) fn x_packed_lean_plan(
    store: &crate::sequence::packed_subject::PackedNucleotide,
    db_gencode: u8,
) -> Result<Arc<XSubjectPlan>> {
    // An unknown genetic code is refused here, as by x_packed_plan.
    x_codon_tables(db_gencode)?;
    let frames = XFrames::of(store.len());
    // Made for one use always (`x_units_translate`): the thread's list, no residues.
    let mut buffers = x_plan_buffers(&XPlanHome::Once, &XFrames::default(), x_frame_buffer);
    buffers.set_unmasked_units(&frames);
    super::x_subject_store::x_count_packed_plan();
    if x_stats() {
        UNIT_RESIDUES[0].fetch_add(1, Ordering::Relaxed);
    }
    Ok(Arc::new(XSubjectPlan {
        frames,
        buffers,
        own: true,
    }))
}

// No NCBI counterpart for the margin: NCBI's scan reads the letters of its chunk
// (aa_ungapped.c:496-501), as the scan loops here do (their blocks follow the scan range); one of
// them (x_scan_byte) also checks that its last word fits in the slice it is given. With a margin
// past the chunk, or the frame's end sentinel when it is nearer, a unit's slice is longer than
// every read, as the frame's slice is; 4,096 residues are 0.08 % of a chunk of 5,000,000.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): the residues a unit's translation runs past its chunk.
const X_UNIT_MARGIN: usize = 4096;

// No NCBI counterpart: the range of a unit's translation (`X_UNIT_MARGIN`); it computes no value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): positions `from..to` of the frame's `aa_seq` that the unit
/// of `chunk` reads: from the chunk's first residue to `X_UNIT_MARGIN` past its end, or to the
/// end sentinel.
fn x_unit_range(aa_len: usize, chunk: TranslatedChunk) -> (usize, usize) {
    let from = 1 + chunk.offset;
    (from, (aa_len + 2).min(from + chunk.length + X_UNIT_MARGIN))
}

// No NCBI counterpart: counters for LOSAT_X_STATS; they do not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): counts `made` buffers for the units' residues and `freed`
/// ones (`search_gapped::XUnitResiduesPool`), with LOSAT_X_STATS.
pub(super) fn x_count_unit_buffers(made: u64, freed: u64) {
    if x_stats() {
        UNIT_RESIDUES[3].fetch_add(made, Ordering::Relaxed);
        UNIT_RESIDUES[4].fetch_add(freed, Ordering::Relaxed);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:805-812
// The part of `subject->sequence` a unit reads, made when the unit runs.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): the residues of `frame` (of a plan without residues) that
/// the unit of `chunk` reads, made into `buffer`; returns the range of `buffer` that holds them,
/// from the chunk's first residue on (see `x_unit_range`).
pub(super) fn x_unit_residues(
    store: &crate::sequence::packed_subject::PackedNucleotide,
    db_gencode: u8,
    frame: &XFrame,
    chunk: TranslatedChunk,
    buffer: &mut Vec<u8>,
) -> Result<std::ops::Range<usize>> {
    let tables = x_codon_tables(db_gencode)?;
    let (from, to) = x_unit_range(frame.aa_len, chunk);
    let (range, codons, vector) = x_frame_residues(
        store,
        tables,
        frame.frame,
        frame.aa_len,
        from,
        to,
        buffer,
        x_xlate_simd(),
    );
    if x_stats() {
        UNIT_RESIDUES[1].fetch_add(1, Ordering::Relaxed);
        UNIT_RESIDUES[2].fetch_add(range.len() as u64, Ordering::Relaxed);
    }
    x_count_codons(vector, codons);
    Ok(range)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1080-1090 (see
// `x_packed_frames_with`)
// The residues at positions `from..to` of the `aa_seq` that `x_packed_frames_with` makes for frame
// `frame`: residue `i` of plus frame `r + 1` is the codon at base `r + 3 * i`; residue `i` of
// minus frame `-(r + 1)` is codon `aa_len - 1 - i` of the phase `p` with `(length - p) % 3 == r`,
// read from the reverse table. The codons are read from the packed bytes that start with the one
// holding the first codon's first base; when that base is the byte's last (a phase of 3 within
// the byte, which the loops do not take) the codon before it is read too and left out.
/// EXPERIMENT (LOSAT_X_TBNUNITXLATE): positions `from..to` (`1 <= from <= to <= aa_len + 2`) of
/// frame `frame` of `store` (`aa_len` residues), made into `buffer` by one strand of one phase;
/// returns the range of `buffer` that holds them, the codons read and those the vector loop read.
/// `simd`: the vector loop where the CPU has it. The buffer only grows (its other bytes are left
/// as they are), so a buffer is filled with zeros once; from 1 MiB on its capacity is one glibc
/// maps (`utils::x_mapped::x_reserve_mapped`), so that its pages are returned when it is freed.
#[allow(clippy::too_many_arguments)]
fn x_frame_residues(
    store: &crate::sequence::packed_subject::PackedNucleotide,
    tables: &XCodonTables,
    frame: i8,
    aa_len: usize,
    from: usize,
    to: usize,
    buffer: &mut Vec<u8>,
    simd: bool,
) -> (std::ops::Range<usize>, usize, usize) {
    let seq_len = store.len();
    assert!(1 <= from && from <= to && to <= aa_len + 2);
    // residues `i0..i1`; position `aa_len + 1` is the end sentinel
    let (i0, i1) = (from - 1, (to - 1).min(aa_len));
    let sentinel = from < to && to == aa_len + 2;
    if i0 >= i1 {
        if !sentinel {
            return (0..0, 0, 0);
        }
        if buffer.is_empty() {
            buffer.push(0);
        }
        buffer[0] = SENTINEL_BYTE;
        return (0..1, 0, 0);
    }
    let r = usize::from(frame.unsigned_abs()) - 1;
    let phase = if frame > 0 { r } else { (seq_len - r) % 3 };
    let codons = (seq_len - phase) / 3;
    assert_eq!(codons, aa_len, "frame {frame} of {seq_len} bases");
    // the first codon read, in the phase's order (a minus frame's residues run backwards)
    let mut first_codon = if frame > 0 { i0 } else { codons - i1 };
    let mut back = 0;
    if (phase + 3 * first_codon) % 4 == 3 {
        first_codon -= 1;
        back = 1;
    }
    let count = i1 - i0 + back;
    let first_base = phase + 3 * first_codon;
    let byte = first_base / 4;
    let packed = store.packed();
    // the bytes of the codons, and 32 more for the groups of the loops
    let end = packed
        .len()
        .min(byte + (first_base % 4 + 3 * count).div_ceil(4) + 32);
    if buffer.len() < count + 2 {
        crate::utils::x_mapped::x_reserve_mapped(buffer, count + 2 - buffer.len());
        buffer.resize(count + 2, 0);
    }
    let bytes = &packed[byte..end];
    let out = &mut buffer[1..=count];
    let vector = if frame > 0 {
        x_phase_one::<false>(bytes, first_base % 4, count, tables, out, simd)
    } else {
        x_phase_one::<true>(bytes, first_base % 4, count, tables, out, simd)
    };
    // codon `j` read is at `buffer[1 + j]` (plus) or `buffer[count - j]` (minus)
    let start = if frame > 0 { 1 + back } else { 1 };
    let mut length = i1 - i0;
    if sentinel {
        buffer[start + length] = SENTINEL_BYTE;
        length += 1;
    }
    (start..start + length, count, vector)
}

#[cfg(test)]
#[path = "x_subject_translate_tests.rs"]
mod tests;
