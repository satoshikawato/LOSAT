//! The subjects' letters as a BLASTN search reads them: from the records, or (EXPERIMENT,
//! `LOSAT_X_BNSTORE`) from packed subjects made while the records were read, whose letters are
//! made again where they are read (`sequence/packed_subject.rs`); and the packed letters of records
//! that keep their letters, made on the threads of the run's search pool (EXPERIMENT,
//! `LOSAT_X_BNPACKPAR`).

use std::sync::atomic::{AtomicU64, Ordering};

use crate::blastinput::fasta_reader::{FastaInputSource, FastaRecord};
use crate::core::blast_encoding::{
    append_subject_ncbi2na_packed, encode_iupac_to_blastna_into, subject_ncbi2na_packed_len,
};
use crate::seqdb::volume::FENCE_SENTRY;
use crate::sequence::packed_subject::PackedNucleotide;
use crate::utils::dust::MaskedInterval;
use crate::utils::threading::SearchPool;
use crate::utils::x_mapped::x_mapped_capacity;

use super::coordination::collect_lowercase_masks;

// No NCBI counterpart: reads the LOSAT_X_BNSTORE variable once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BNSTORE): a switch of the strict set (`utils/xswitch.rs`): on unless it
/// is `0`.
pub(crate) fn x_bnstore() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNSTORE"))
}

// No NCBI counterpart: reads the LOSAT_X_BNPACKPAR variable once; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_BNPACKPAR): a switch of the strict set (`utils/xswitch.rs`): on unless it
/// is `0`.
fn x_bnpackpar() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNPACKPAR"))
}

/// The packed letters of the records of a subject set, by record index: the packed bytes of the
/// records in the buffers of `pieces`, in record order, and where each record's start. `Default`:
/// no records.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
#[derive(Default)]
pub(crate) struct PackedRecords {
    pieces: Vec<Vec<u8>>,
    /// The piece of each record and the start of its bytes there.
    places: Vec<(usize, usize)>,
}

impl PackedRecords {
    /// The packed letters of record `index` (`encode_subject_ncbi2na_packed` of its letters).
    pub(crate) fn get(&self, index: usize) -> &[u8] {
        let (piece, start) = self.places[index];
        let letters = &self.pieces[piece];
        match self.places.get(index + 1) {
            Some(&(next, end)) if next == piece => &letters[start..end],
            _ => &letters[start..],
        }
    }
}

/// The packed letters of `records`: `encode_subject_ncbi2na_packed` of each record's letters
/// (`PreparedSubjects::pack_letters`, for a subject set whose records keep their letters).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:513-520
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:427-431
///
/// Each subject's packed letters are made from its own letters, its ambiguous letters resolved
/// with a generator of its own (seeded with its length), so they do not depend on the other
/// subjects or on the order in which the subjects are packed.
///
/// No NCBI counterpart for the threads: EXPERIMENT (LOSAT_X_BNPACKPAR, on unless it is `0`), the
/// records are packed on the threads of `pool`, the run's search pool (`pack_records`).
pub(crate) fn x_pack_records(records: &[FastaRecord], pool: &SearchPool<'_>) -> PackedRecords {
    pack_records(records, pool, x_bnpackpar(), &|_| {})
}

/// `x_pack_records` with the switch's value `on`. The buffers of the pieces (`pieces`) and the
/// records' places are allocated here, whatever the switch. With `on` and a pool that has threads,
/// each piece is packed on a thread of `pool`, into its own buffer, and allocates nothing, so the
/// threads do not meet in the allocator (threaded WebAssembly has one lock for it). Without threads
/// (a search of one thread, whose pool is its caller; a build without the `parallel` feature;
/// WebAssembly without `wasm-threads`) and with the switch at `0`, this thread packs them one after
/// another. Every set of records takes the pool when it has threads: no size, count or option
/// chooses the form. Only which thread packs a record changes; no byte does.
/// `probe` is called with each record packed on the pool, on the thread that packs it;
/// production passes `|_| {}`, which the compiler removes (the unit tests pass a closure that
/// looks at the thread).
fn pack_records<P: Fn(&FastaRecord) + Sync>(
    records: &[FastaRecord],
    pool: &SearchPool<'_>,
    on: bool,
    probe: &P,
) -> PackedRecords {
    let (pieces, places) = pieces(records, pool.threads());
    let pieces = if on && pool.enabled() {
        POOL_PACKED.fetch_add(records.len() as u64, Ordering::Relaxed);
        pack_on_pool(pieces, pool, probe)
    } else {
        SERIAL_PACKED.fetch_add(records.len() as u64, Ordering::Relaxed);
        pieces
            .into_iter()
            .map(|piece| piece.pack(&|_| {}))
            .collect()
    };
    PackedRecords { pieces, places }
}

// No NCBI counterpart: the threads of the packing; it does not change any value NCBI computes.
/// The packed letters of each of `pieces`, each packed by a job of its own on the threads of `pool`.
fn pack_on_pool<P: Fn(&FastaRecord) + Sync>(
    pieces: Vec<Piece<'_>>,
    pool: &SearchPool<'_>,
    probe: &P,
) -> Vec<Vec<u8>> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        use rayon::prelude::*;
        pool.install(|| {
            pieces
                .into_par_iter()
                .with_max_len(1)
                .map(|piece| piece.pack(probe))
                .collect()
        })
    }
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    {
        let _ = pool;
        pieces.into_iter().map(|piece| piece.pack(probe)).collect()
    }
}

/// Consecutive records of a subject set and an empty buffer with the room for their packed bytes.
struct Piece<'a> {
    records: &'a [FastaRecord],
    letters: Vec<u8>,
}

impl Piece<'_> {
    /// The packed letters of the piece's records, one after another.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:513-520
    fn pack<P: Fn(&FastaRecord)>(self, probe: &P) -> Vec<u8> {
        let mut letters = self.letters;
        for record in self.records {
            probe(record);
            append_subject_ncbi2na_packed(record.seq(), &mut letters);
        }
        letters
    }
}

// No NCBI counterpart: the shares of the threads; it does not change any value NCBI computes.
/// `records` cut into pieces of consecutive records, and each record's place (`PackedRecords`): a
/// piece ends with the record that brings its packed bytes to an eighth of a thread's share of the
/// set's, so there are at most `8 * threads + 1`. A record that long ends its piece, so different
/// threads can take the long records at the head of a genome's file, and short records travel
/// together. Each piece has a buffer of its own: one for the set can be longer than any part of
/// the heap that reading the records left free.
fn pieces(records: &[FastaRecord], threads: usize) -> (Vec<Piece<'_>>, Vec<(usize, usize)>) {
    let packed_len = |record: &FastaRecord| subject_ncbi2na_packed_len(record.seq().len());
    let total: usize = records.iter().map(packed_len).sum();
    let enough = total.div_ceil(8 * threads).max(1);
    let mut pieces = Vec::new();
    let mut places = Vec::with_capacity(records.len());
    let (mut from, mut bytes) = (0, 0);
    for (index, record) in records.iter().enumerate() {
        places.push((pieces.len(), bytes));
        bytes += packed_len(record);
        if bytes >= enough || index + 1 == records.len() {
            pieces.push(Piece {
                records: &records[from..=index],
                letters: Vec::with_capacity(bytes),
            });
            (from, bytes) = (index + 1, 0);
        }
    }
    (pieces, places)
}

/// The records of a FASTA subject set and their letters, by subject index: the records' own, or
/// (EXPERIMENT, `LOSAT_X_BNSTORE`) the packed subjects of records that keep none; with `-db`, the
/// reported sequences' records and their stored data (`database::reported_subjects`). Every read
/// gives the bytes the records' letters give (the comparison tests of `packed_subject.rs`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:515-520
/// NCBI keeps the subjects in its scope and makes each form a stage reads from it: the packed
/// bases of the preliminary stage, the blastna letters of the traceback, the IUPAC letters of the
/// report.
#[derive(Clone, Copy)]
pub(crate) struct SubjectLetters<'a> {
    records: &'a [FastaRecord],
    /// The letters of every record, packed (the records keep none): EXPERIMENT (LOSAT_X_BNSTORE)
    /// for a subject set, and a database's reported sequences.
    stores: Option<&'a [PackedNucleotide]>,
    /// The records whose letters are another sequence's, whose record the writers write for a
    /// reported database sequence (`database::ReportedSubjects::held`, ascending; line DBID
    /// hr-2): its ranges may pass that sequence's end (`pairwise::context_rows_into`).
    held: &'a [u32],
}

/// Whether the positions `[from, to)` of a record's letters, up to their end, hold the gap character
/// `-`. The FASTA reader drops one (`fasta_reader::reader`'s `HyphenToIgnoreAndWarn`), so only a
/// library caller's record (`FastaRecord::new`) does.
pub(crate) fn hold_gap_character(letters: &[u8], from: usize, to: usize) -> bool {
    letters
        .get(from..to.min(letters.len()))
        .is_some_and(|letters| letters.contains(&b'-'))
}

impl<'a> SubjectLetters<'a> {
    /// The letters of `records`: their own, or with `stores` those of their packed subjects, one
    /// per record.
    pub(crate) fn new(records: &'a [FastaRecord], stores: Option<&'a [PackedNucleotide]>) -> Self {
        if let Some(stores) = stores {
            assert_eq!(records.len(), stores.len(), "one packed subject per record");
        }
        Self {
            records,
            stores,
            held: &[],
        }
    }

    /// These letters, where those of the records `held` (ascending) are another sequence's.
    pub(crate) fn with_held(self, held: &'a [u32]) -> Self {
        Self { held, ..self }
    }

    /// Whether the letters of subject `index` are another sequence's (`with_held`).
    pub(crate) fn held(&self, index: usize) -> bool {
        u32::try_from(index).is_ok_and(|index| self.held.binary_search(&index).is_ok())
    }

    /// The records.
    pub(crate) fn records(&self) -> &'a [FastaRecord] {
        self.records
    }

    /// The packed subjects, when the records keep no letters.
    pub(crate) fn stores(&self) -> Option<&'a [PackedNucleotide]> {
        self.stores
    }

    /// The number of letters of subject `index`.
    pub(crate) fn len(&self, index: usize) -> usize {
        match self.stores {
            Some(stores) => stores[index].len(),
            None => self.records[index].seq().len(),
        }
    }

    /// Whether the letters `[from, to)` of subject `index` (`upper_letters`) hold the gap
    /// character `-`: a packed subject's runs of NCBI4na 0 there
    /// (`PackedNucleotide::holds_gap_code_in`), as a database nucleotide's ambiguity run can be, or
    /// a record's own letters (`hold_gap_character`).
    pub(crate) fn gap_letters(&self, index: usize, from: usize, to: usize) -> bool {
        match self.stores {
            Some(stores) => stores
                .get(index)
                .is_some_and(|store| store.holds_gap_code_in(from, to)),
            None => hold_gap_character(self.records[index].seq(), from, to),
        }
    }

    /// The lower-case intervals of subject `index` (`collect_lowercase_masks` of its letters).
    pub(crate) fn lowercase_masks(&self, index: usize) -> Vec<MaskedInterval> {
        match self.stores {
            Some(stores) => stores[index].lowercase().to_vec(),
            None => collect_lowercase_masks(self.records[index].seq()),
        }
    }

    /// The letters `[from, to)` of subject `index` in upper case (the letters of a report row).
    pub(crate) fn upper_letters(&self, index: usize, from: usize, to: usize) -> Vec<u8> {
        if self.stores.is_some() {
            ROWS_MADE.fetch_add(1, Ordering::Relaxed);
        }
        self.upper_letters_uncounted(index, from, to)
    }

    /// `upper_letters` for the SEQ of an outfmt 17 record, which `[X_STATS] BNSTORE rows_made=`
    /// (the report rows of the other formats) does not count.
    pub(crate) fn upper_letters_uncounted(&self, index: usize, from: usize, to: usize) -> Vec<u8> {
        match self.stores {
            Some(stores) => {
                let mut letters = Vec::new();
                stores[index].letters_into(from, to, &mut letters);
                letters
            }
            None => self.records[index].seq()[from..to].to_ascii_uppercase(),
        }
    }
}

/// EXPERIMENT (LOSAT_X_BNSTORE): the blastna letters of a packed subject in its traceback
/// (`encode_iupac_to_blastna` of the record's letters), into `out`.
pub(crate) fn x_blastna_into(store: &PackedNucleotide, out: &mut Vec<u8>) {
    BLASTNA_MADE.fetch_add(1, Ordering::Relaxed);
    store.blastna_into(out);
}

/// EXPERIMENT (LOSAT_X_BNSTORE): `x_blastna_into` decoded on the threads of `pool`
/// (`PackedNucleotide::blastna_into_par`; on this thread without a pool).
pub(crate) fn x_blastna_into_pool(
    store: &PackedNucleotide,
    out: &mut Vec<u8>,
    pool: &SearchPool<'_>,
) {
    BLASTNA_MADE.fetch_add(1, Ordering::Relaxed);
    if pool.enabled() {
        pool.install(|| store.blastna_into_par(out));
    } else {
        store.blastna_into(out);
    }
}

// No NCBI counterpart: LOSAT's speed (`x_blastna_ranges`).
/// The bases that `x_blastna_ranges` decodes as one piece: 128 Ki, those of a piece of
/// `PackedNucleotide::blastna_into_par`.
const RANGE_PIECE: usize = 128 * 1024;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1565-1595
// NCBI fetches a database's sequence so (`GetAmbigPartialSeq`), and a `-subject` record whole; the
// letters inside the ranges are the same.
/// EXPERIMENT (LOSAT_X_BNTBRANGE): the blastna letters of a subject set's record of `length` bases
/// in `ranges` only (`[from, to)`, sorted, disjoint and more than one base apart, within the record:
/// `common::database::x_partial_ranges`), with `FENCE_SENTRY` before and after each range that does
/// not reach an end of the record, and zero elsewhere: the letters of a database's sequence in the
/// same traceback (`SequenceBlock::x_nucleotide_blastna_ranges`), without the sentinel bytes. They
/// come from the packed subject `store`, or from the record's `letters`.
///
/// The buffer is zeroed by the allocator; from `x_mapped::X_MAPPED_FROM` on glibc maps it, so its
/// pages outside the ranges are never written. The ranges are decoded in pieces of `RANGE_PIECE`
/// bases on the threads of `pool`, or on this thread without a pool or when they hold no more than
/// one piece (as `PackedNucleotide::blastna_into_par`).
pub(crate) fn x_blastna_ranges(
    store: Option<&PackedNucleotide>,
    letters: Option<&[u8]>,
    length: usize,
    ranges: &[(usize, usize)],
    pool: &SearchPool<'_>,
) -> Vec<u8> {
    debug_assert!(ranges.windows(2).all(|pair| pair[0].1 + 1 < pair[1].0));
    if store.is_some() {
        BLASTNA_MADE.fetch_add(1, Ordering::Relaxed);
    }
    let mut out = vec![0u8; x_mapped_capacity(length, 1)];
    out.truncate(length);
    let mut pieces: Vec<(usize, &mut [u8])> = Vec::with_capacity(ranges.len());
    let (mut rest, mut at) = (out.as_mut_slice(), 0);
    for &(from, to) in ranges {
        let (_, after) = std::mem::take(&mut rest).split_at_mut(from - at);
        let (range, after) = after.split_at_mut(to - from);
        for (index, piece) in range.chunks_mut(RANGE_PIECE).enumerate() {
            pieces.push((from + index * RANGE_PIECE, piece));
        }
        (rest, at) = (after, to);
    }
    decode_pieces(pieces, store, letters, pool);
    for &(from, to) in ranges {
        if from > 0 {
            out[from - 1] = FENCE_SENTRY;
        }
        if to < length {
            out[to] = FENCE_SENTRY;
        }
    }
    out
}

/// The blastna letters of a subject set's record in ranges only, as `x_blastna_ranges` decodes them,
/// but one range after the other without the bases between: for a reader that reads each HSP between
/// its ends (the re-evaluation of an `-ungapped` search) while the preliminary stage's tables are
/// held. The letters are never more than the whole record's.
pub(crate) struct XRangeLetters {
    ranges: Vec<(usize, usize)>,
    /// The place in `letters` of each range's first letter.
    starts: Vec<usize>,
    letters: Vec<u8>,
}

impl XRangeLetters {
    /// The letters of `ranges` (`x_blastna_ranges`' arguments).
    pub(crate) fn new(
        store: Option<&PackedNucleotide>,
        letters: Option<&[u8]>,
        ranges: Vec<(usize, usize)>,
        pool: &SearchPool<'_>,
    ) -> Self {
        if store.is_some() {
            BLASTNA_MADE.fetch_add(1, Ordering::Relaxed);
        }
        let mut starts = Vec::with_capacity(ranges.len());
        let mut bases = 0;
        for &(from, to) in &ranges {
            starts.push(bases);
            bases += to - from;
        }
        let mut out = vec![0u8; bases];
        let mut pieces: Vec<(usize, &mut [u8])> = Vec::with_capacity(ranges.len());
        let mut rest = out.as_mut_slice();
        for &(from, to) in &ranges {
            let (range, after) = std::mem::take(&mut rest).split_at_mut(to - from);
            for (index, piece) in range.chunks_mut(RANGE_PIECE).enumerate() {
                pieces.push((from + index * RANGE_PIECE, piece));
            }
            rest = after;
        }
        decode_pieces(pieces, store, letters, pool);
        XRangeLetters {
            ranges,
            starts,
            letters: out,
        }
    }

    /// The letters of the range that holds the record's base `at`, and the offset in the record of
    /// the first of them.
    pub(crate) fn range_of(&self, at: usize) -> (&[u8], usize) {
        let index = self.ranges.partition_point(|range| range.0 <= at) - 1;
        let (from, to) = self.ranges[index];
        let start = self.starts[index];
        (&self.letters[start..start + (to - from)], from)
    }
}

/// The blastna letters of each of `pieces` (its first base in the record, and its room), from the
/// packed subject `store` or the record's `letters`, on the threads of `pool` when they hold more
/// than `RANGE_PIECE` bases.
fn decode_pieces(
    pieces: Vec<(usize, &mut [u8])>,
    store: Option<&PackedNucleotide>,
    letters: Option<&[u8]>,
    pool: &SearchPool<'_>,
) {
    let decode = |(from, piece): (usize, &mut [u8])| match (store, letters) {
        (Some(store), _) => store.blastna_range_into(from, piece),
        (None, Some(letters)) => {
            encode_iupac_to_blastna_into(&letters[from..from + piece.len()], piece)
        }
        (None, None) => unreachable!("a subject set's record is packed or has its letters"),
    };
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        use rayon::prelude::*;
        let bases: usize = pieces.iter().map(|(_, piece)| piece.len()).sum();
        if pool.enabled() && bases > RANGE_PIECE {
            pool.install(|| pieces.into_par_iter().for_each(decode));
            return;
        }
    }
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    let _ = pool;
    pieces.into_iter().for_each(decode);
}

/// EXPERIMENT (LOSAT_X_BNSTORE): the subject records (`read_subjects` without a range), each one's
/// letters packed as soon as it has been read, so the letters of the whole set are never held at
/// once. The records keep their deflines and messages and no letters. If a record holds a byte
/// without an ncbi4na code (the CLI reader admits none), every record keeps its letters and no
/// packed subject is returned: the search then reads the letters as without the switch.
pub(crate) fn x_read_subject_stores<R: std::io::Read>(
    source: &mut FastaInputSource<R>,
    warn: &mut dyn FnMut(&[u8]) -> std::io::Result<()>,
) -> anyhow::Result<(Vec<FastaRecord>, Option<Vec<PackedNucleotide>>)> {
    let read =
        crate::blastinput::fasta_reader::read_subjects_map(source, None, warn, |mut record| {
            let store = PackedNucleotide::from_subject_letters(&record.sequence);
            if store.is_some() {
                record.sequence = Vec::new();
            }
            Ok((record, store))
        })?;
    if read.iter().all(|(_, store)| store.is_some()) {
        let (records, stores): (_, Vec<PackedNucleotide>) = read
            .into_iter()
            .map(|(record, store)| (record, store.expect("every record packed")))
            .unzip();
        STORED_SUBJECTS.store(stores.len() as u64, Ordering::Relaxed);
        STORED_BYTES.store(
            stores.iter().map(|store| store.heap_bytes() as u64).sum(),
            Ordering::Relaxed,
        );
        return Ok((records, Some(stores)));
    }
    Ok((
        read.into_iter()
            .map(|(mut record, store)| {
                if let Some(store) = store {
                    store.ascii_into(&mut record.sequence);
                }
                record
            })
            .collect(),
        None,
    ))
}

// No NCBI counterpart: counters for LOSAT_X_STATS that tell whether the packed subjects were
// used; they do not change any value NCBI computes.
/// Subjects read packed, and the bytes their packed forms hold.
static STORED_SUBJECTS: AtomicU64 = AtomicU64::new(0);
static STORED_BYTES: AtomicU64 = AtomicU64::new(0);
/// The times the blastna letters of a packed subject were made (its traceback).
static BLASTNA_MADE: AtomicU64 = AtomicU64::new(0);
/// The report rows whose subject letters were made from a packed subject (with `-db`, the reported
/// sequences' stored data).
static ROWS_MADE: AtomicU64 = AtomicU64::new(0);
// No NCBI counterpart: counters for LOSAT_X_STATS that tell where the records of a subject set
// that keeps its letters were packed (`x_pack_records`); they do not change any value NCBI
// computes.
/// Records packed on a search pool (EXPERIMENT, LOSAT_X_BNPACKPAR), and on the caller's thread.
static POOL_PACKED: AtomicU64 = AtomicU64::new(0);
static SERIAL_PACKED: AtomicU64 = AtomicU64::new(0);

/// The summary lines (printed by `main` at exit) with LOSAT_X_STATS: the subjects held packed, the
/// bytes of their packed forms, the times their blastna letters were made and the report rows
/// made from them; and the records of a subject set that keeps its letters packed on a search
/// pool and on the caller's thread.
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        crate::report::ostream::diag_line!(
            "[X_STATS] BNSTORE subjects={} stored_bytes={} blastna_made={} rows_made={}",
            STORED_SUBJECTS.load(Ordering::Relaxed),
            STORED_BYTES.load(Ordering::Relaxed),
            BLASTNA_MADE.load(Ordering::Relaxed),
            ROWS_MADE.load(Ordering::Relaxed)
        );
        crate::report::ostream::diag_line!(
            "[X_STATS] BNPACKPAR pool_records={} serial_records={}",
            POOL_PACKED.load(Ordering::Relaxed),
            SERIAL_PACKED.load(Ordering::Relaxed)
        );
    }
}

#[cfg(test)]
#[path = "x_subject_store_tests.rs"]
mod tests;
