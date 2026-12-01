//! The database masking of a search of a protein database (`-db_soft_mask`, `-db_hard_mask`;
//! series NP, M4b): what BLASTP and BLASTX share, and what TBLASTN and TBLASTX take for their
//! own chunks and reports. The options, their resolution and their refusals are
//! `blastinput::db_mask`; the archive's and the search strategy's program options are
//! `algorithm::common::database::note_archive_database_masking`; the `Masked using:` lines are
//! `algorithm::common::database::pairwise_database_masked`. Here are the parts of the search:
//!
//! - [`SearchMask`]: the resolved algorithm and kind that the search reads;
//! - [`SubjectMasks`]: a reader of the stored masks of database sequences, one block of them at a
//!   time, with the preliminary stage's read errors;
//! - [`SubjectPlan`]: the scan ranges (`-db_soft_mask`) or the hard chunks (`-db_hard_mask`) of a
//!   sequence with masks, from the complement of its masks (`core::subject_split`);
//! - [`mask_protein_letters`]: the letters of NCBI's later fetches with `-db_hard_mask`;
//! - [`shown_subject_masks`] (on [`mask_meets_hsps`], which a subject set's rows use too),
//!   [`read_shown_stored`], [`shown_db_mask_runs`] ([`ShownDbMasks`], which BLASTN's rows read:
//!   `blastn::pairwise::Rows`), [`shown_db_masks`] and [`shown_db_subject_masks`]: the masks that
//!   the pairwise report shows in lower case, by NCBI's Seq-id ([`subject_id_keys`]).
//!
//! Nothing here runs in a search without the options: each program chooses its masked kernel once
//! per call.

use std::collections::HashMap;

use anyhow::Result;
use rustc_hash::FxHashMap;

use crate::blastinput::db_mask::{MaskKind, ResolvedMask};
use crate::core::subject_split::{complement_masks, HardChunk, HardSplitState};
use crate::report::pairwise::PairwiseHit;
use crate::seqdb::{AmbiguityRun, BlockMasks, BlockRange, MaskBlock, SeqDb, SeqDbError};
use crate::seqid::defline_set::ordered_key;
use crate::seqid::model::{Dbtag, ObjectId};
use crate::seqid::ParsedSeqId;
use crate::sequence::packed_subject::PackedNucleotide;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1631-1636
// A protein's copied fetch writes the letter 21 over every masked residue of the slice it reads
// (`s_SeqDBMaskSequence`, seqdbvol.cpp:1518-1539).
/// NCBIstdaa `X` (21): the letter of every masked residue in NCBI's fetches of a protein database
/// sequence after the preliminary stage of a search with `-db_hard_mask`.
pub(crate) const HARD_MASK_PROTEIN_LETTER: u8 = 21;

/// The database masking that a search reads ([`ResolvedMask`]): the algorithm's database-wide id
/// and the kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SearchMask {
    /// The filtering algorithm (`MaskAlgorithms::ids`).
    pub(crate) algo_id: i32,
    /// `-db_soft_mask` or `-db_hard_mask`.
    pub(crate) kind: MaskKind,
}

impl SearchMask {
    /// The masking of a search resolved to `resolved` (`None`: a search without it, also after
    /// the formatter's warning).
    pub(crate) fn of(resolved: Option<&ResolvedMask>) -> Option<Self> {
        resolved.map(|mask| SearchMask {
            algo_id: mask.id,
            kind: mask.kind,
        })
    }

    /// Whether the search hard-masks its subjects (`-db_hard_mask`).
    pub(crate) fn hard(self) -> bool {
        self.kind == MaskKind::Hard
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-321
// Every fetch of a sequence of a masked search reads the sequence's masks of the search's
// algorithm (`GetMaskData`); LOSAT reads them for a block of sequences at a time.
/// The stored masks of a database's sequences of one algorithm, read for a window of up to
/// `window` sequences at a time (`SeqDb::read_mask_block`): a preliminary stage reads its
/// sequences in order and takes a large window, a later stage reads them in the order of its
/// matches and takes a window of one sequence. One per worker.
#[derive(Debug)]
pub(crate) struct SubjectMasks {
    block: MaskBlock,
    /// The sequences that `block` holds (the ordinal id of the first, the end), once read.
    held: Option<BlockRange>,
    window: u32,
}

impl Default for SubjectMasks {
    fn default() -> Self {
        Self::with_window(PRELIMINARY_WINDOW)
    }
}

/// The window of [`SubjectMasks`] in a preliminary stage, which reads the sequences in order.
pub(crate) const PRELIMINARY_WINDOW: u32 = 4096;

impl SubjectMasks {
    /// A reader that reads the masks of `window` sequences at a time (at least one).
    pub(crate) fn with_window(window: u32) -> Self {
        SubjectMasks {
            block: MaskBlock::default(),
            held: None,
            window: window.max(1),
        }
    }

    /// The stored masks of database sequence `ordinal` for the algorithm `algo_id`
    /// (`[start, end)`, in the order stored; none for a sequence without mask data), with the
    /// reader's error as `error` makes it for `program` (`shared::search_read_error_of` in a
    /// preliminary stage, `shared::database_error_of` after it). A volume without the algorithm
    /// was refused before the search (`SeqDb::check_search_masks`).
    pub(crate) fn of(
        &mut self,
        db: &SeqDb,
        ordinal: u32,
        algo_id: i32,
        error: fn(&SeqDbError, &str) -> anyhow::Error,
        program: &str,
    ) -> Result<&[(u32, u32)]> {
        let held = self
            .held
            .filter(|range| range.first_ordinal <= ordinal && ordinal < range.end_ordinal());
        let range = match held {
            Some(range) => range,
            None => {
                let end = ordinal
                    .saturating_add(self.window)
                    .min(db.num_seqs())
                    .max(ordinal.saturating_add(1));
                let Some(range) = db.x_block_range(ordinal, end) else {
                    anyhow::bail!(
                        "LOSAT internal error: database sequence {ordinal} is not in the database"
                    );
                };
                self.held = Some(range);
                range
            }
        };
        db.read_mask_block(range, algo_id, &mut self.block);
        match self
            .block
            .ranges(range.first + (ordinal - range.first_ordinal))
        {
            Ok(BlockMasks::Ranges(stored)) => Ok(stored),
            Ok(BlockMasks::NoMaskData) => Ok(&[]),
            Ok(BlockMasks::AlgorithmNotInVolume) => Err(anyhow::anyhow!(
                "LOSAT internal error: the volume of sequence {ordinal} has no mask algorithm \
                 {algo_id}"
            )),
            Err(read) => Err(error(read.error(), program)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:162-176
// A soft-masked sequence's complement ranges are its scan ranges; a hard-masked one's are its
// hard ranges, each searched as its own chunk (`s_GetNextSubjectChunk`, blast_engine.c:221-311),
// whose HSPs move by the chunk's offset and join the sequence's list (blast_engine.c:575-584).
/// How a database sequence with masks is searched: its scan ranges or its hard chunks. A sequence
/// without masks is searched as in a search without the options (its one range is the whole
/// sequence, which every scan reads without ranges).
#[derive(Debug, Default)]
pub(crate) struct SubjectPlan {
    /// `-db_soft_mask`: the scan ranges (`seq_ranges`), the complement of the masks in the order
    /// stored (`complement_masks`).
    pub(crate) ranges: Vec<(i32, i32)>,
    /// `-db_hard_mask`: the chunker over the hard ranges (residual 0: the protein programs').
    pub(crate) split: HardSplitState,
}

impl SubjectPlan {
    /// The scan ranges of a sequence of `length` letters with the stored masks `masks` (never
    /// empty), for `-db_soft_mask`.
    pub(crate) fn soft(&mut self, masks: &[(u32, u32)], length: usize) -> &[(i32, i32)] {
        complement_masks(masks, length, &mut self.ranges);
        &self.ranges
    }

    /// Starts the hard chunks of a sequence of `length` letters with the stored masks `masks`
    /// (never empty), for `-db_hard_mask`; [`SubjectPlan::next_chunk`] gives them in order.
    pub(crate) fn start_hard(&mut self, masks: &[(u32, u32)], length: usize) {
        let mut ranges = std::mem::take(&mut self.split.ranges);
        complement_masks(masks, length, &mut ranges);
        self.split.start(length, ranges, false);
    }

    /// The next hard chunk (`None`: none left), with NCBI's chunk overlap (`DBSEQ_CHUNK_OVERLAP`,
    /// which NCBI's merge takes after every chunk that ends a range, as it compares the chunk's
    /// offset with the next range's left). BLASTP and BLASTX search every chunk, whatever its
    /// length (`algorithm::common::hard_chunk_walk::DiagonalWalk::chunk`), and merge each chunk's
    /// HSPs across `chunk.overlap` via `core::blast_hits::merge_subject_chunk_hsps`
    /// (`Blast_HSPListsMerge`, series NP, M4b-3d).
    pub(crate) fn next_chunk(&mut self) -> Option<HardChunk> {
        self.split
            .next_chunk(crate::core::subject_split::DBSEQ_CHUNK_OVERLAP)
    }

    /// Every hard chunk of the sequence started by [`SubjectPlan::start_hard`], in order, into
    /// `chunks` (which it replaces).
    pub(crate) fn hard_chunks(&mut self, chunks: &mut Vec<HardChunk>) {
        chunks.clear();
        while let Some(chunk) = self.next_chunk() {
            chunks.push(chunk);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1539
// The mask letter goes over each mask's letters inside the fetched range, the masks taken in
// the order stored from the first that ends after the range's start until the first that starts
// at or after its end.
/// Writes [`HARD_MASK_PROTEIN_LETTER`] over the residues of `residues` (a whole protein sequence,
/// from its first residue) that the stored masks `masks` cover, as NCBI's fetch of the sequence
/// after the preliminary stage does with `-db_hard_mask` (masks past the sequence are cut at its
/// end; masks that overlap or nest, or are out of the order of their start, are each written, and
/// NCBI's scan stops at the first mask that starts at or past the end).
pub(crate) fn mask_protein_letters(residues: &mut [u8], masks: &[(u32, u32)]) {
    let end = residues.len();
    let mut i = 0;
    while i < masks.len() && masks[i].1 == 0 {
        i += 1;
    }
    while i < masks.len() && (masks[i].0 as usize) < end {
        let from = masks[i].0 as usize;
        let to = (masks[i].1 as usize).min(end);
        if from < to {
            residues[from..to].fill(HARD_MASK_PROTEIN_LETTER);
        }
        i += 1;
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1539, 1672
// A nucleotide's copied fetch writes ncbi4na B (C, G or T) over every masked base after its
// ambiguities.
/// ncbi4na `B` (14): the code of every masked base in NCBI's fetches of a nucleotide database
/// sequence after the preliminary stage of a search with `-db_hard_mask` (TBLASTN, TBLASTX).
pub(crate) const HARD_MASK_NUCLEOTIDE_CODE: u8 = 14;

/// The store `store` of a nucleotide database sequence as NCBI's fetches after the preliminary
/// stage read it with `-db_hard_mask`: its ambiguity runs, then [`HARD_MASK_NUCLEOTIDE_CODE`] over
/// the bases that the stored masks `masks` cover, taken in the order of
/// [`mask_protein_letters`] (masks past the sequence are cut at its end). The packed bases are
/// the store's: the preliminary stage reads them unmasked.
pub(crate) fn mask_nucleotide_store(
    store: &PackedNucleotide,
    masks: &[(u32, u32)],
) -> PackedNucleotide {
    let end = store.len();
    let mut runs = store.ambiguity_runs().to_vec();
    let mut i = 0;
    while i < masks.len() && masks[i].1 == 0 {
        i += 1;
    }
    while i < masks.len() && (masks[i].0 as usize) < end {
        let from = masks[i].0;
        let to = (masks[i].1 as usize).min(end) as u32;
        if from < to {
            runs.push(AmbiguityRun {
                offset: from,
                length: to - from,
                ncbi4na: HARD_MASK_NUCLEOTIDE_CODE,
            });
        }
        i += 1;
    }
    PackedNucleotide::x_from_stored_buffer(store.packed().to_vec(), end, &runs)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1586-1601 and
// c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:109-139
// The report's masks of a database sequence are those of its stored masks that hold a letter
// and meet the closed range from an HSP's subject offset to its end (one past its last letter).
/// The stored masks `masks` of a database sequence that the pairwise report shows in lower case
/// with the HSPs whose subject ranges are `hsp_ranges` (`[offset, end)` each, end one past the
/// last letter): each mask with a letter that meets the closed range `[offset, end]` of one of
/// them, in the order stored.
pub(crate) fn shown_subject_masks<'a>(
    masks: &'a [(u32, u32)],
    hsp_ranges: &'a [(usize, usize)],
) -> impl Iterator<Item = (usize, usize)> + 'a {
    masks
        .iter()
        .map(|&(start, end)| (start as usize, end as usize))
        .filter(move |&(start, end)| mask_meets_hsps(start, end, hsp_ranges.iter().copied()))
}

// seqinfosrc_seqdb.cpp:121-133 and seqinfosrc_seqvec.cpp:109-125: the one test of which masks a
// sequence's HSPs show, for a database (`shown_subject_masks`) and a subject set alike.
/// Whether the mask `[start, end)` holds a letter and meets the closed range `[offset, end]` of
/// one of the HSPs whose subject ranges are `hsp_ranges` (`(offset, end)` each, end one past the
/// last letter).
pub(crate) fn mask_meets_hsps(
    start: usize,
    end: usize,
    hsp_ranges: impl IntoIterator<Item = (usize, usize)>,
) -> bool {
    start < end
        && hsp_ranges
            .into_iter()
            .any(|(offset, hsp_end)| start <= hsp_end && offset < end)
}

/// The stored masks of the algorithm `algo_id` of each subject rank of `hits` (the pairwise rows),
/// read from `db` at the rank's ordinal id (`ordinal`; a rank without one has none); `program`
/// names the read errors (`database_error_of`).
pub(crate) fn read_shown_stored(
    hits: &[PairwiseHit],
    db: &SeqDb,
    algo_id: i32,
    program: &str,
    ordinal: impl Fn(u32) -> Option<u32>,
) -> Result<HashMap<u32, Vec<(u32, u32)>>> {
    let mut reader = SubjectMasks::with_window(1);
    let mut stored = HashMap::new();
    for hit in hits {
        let rank = hit.hit.s_idx;
        if stored.contains_key(&rank) {
            continue;
        }
        let Some(ordinal) = ordinal(rank) else {
            continue;
        };
        let masks = reader.of(
            db,
            ordinal,
            algo_id,
            crate::algorithm::common::database::database_error_of,
            program,
        )?;
        stored.insert(rank, masks.to_vec());
    }
    Ok(stored)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:115-116
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqinfosrc_aux.cpp:51-69
// The masks of a sequence carry its first Seq-id; its Seq-aligns carry its first GI, else that
// first Seq-id. A database without parsed Seq-ids names each sequence `gnl|BL_ORD_ID|oid`.
/// The [`ordered_key`]s of the first Seq-id of a database sequence (`CSeqDB::GetSeqIDs` of `oid`,
/// its first: NCBI's subject masks are kept under it), where it is not its Seq-align id (`None`
/// where it is), and of its Seq-align id (`DeflineSet::alignment_id`: a row looks the masks up by
/// it): those of its parsed Seq-ids `parsed`, or `gnl|BL_ORD_ID|oid` for both.
pub(crate) fn subject_id_keys(
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    oid: crate::seqdb::Oid,
) -> (Option<Vec<u8>>, Vec<u8>) {
    match parsed {
        Some(parsed) => {
            let alignment_id = parsed.alignment_id();
            let first = parsed
                .first_seq_id()
                .filter(|&first| first != alignment_id)
                .map(ordered_key);
            (first, ordered_key(alignment_id))
        }
        None => {
            let id = ParsedSeqId::General(Dbtag {
                db: b"BL_ORD_ID".to_vec(),
                tag: ObjectId::Id(oid.get() as i32),
            });
            (None, ordered_key(&id))
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1568-1601
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1046-1052 and 1247-1250
// A query's subject masks go, in the order of its hit list, into a map by the first Seq-id of
// each sequence (a sequence with none that meets its HSPs adds nothing; a later sequence's
// replace an earlier one's of an equal Seq-id), and each row of the pairwise report shows the
// entry of its Seq-align id. Two database sequences share a Seq-id only across databases with
// parsed Seq-ids (`-db "a b"`, an alias of both): each row then shows the masks of the last
// sequence whose first Seq-id is that id (a sequence whose first Seq-id is another one, such as
// `gb|..|gi|N|` under the Seq-align id `gi|N`, does not count: [`subject_id_keys`]).
/// The subject masks that the pairwise rows `hits` (in the order of the hit lists) show in lower
/// case, by (query, subject rank), inclusive ([`shown_db_masks`] of the rows' subject ranges).
pub(crate) fn shown_db_subject_masks<'a>(
    hits: &[PairwiseHit],
    stored: impl Fn(u32) -> Option<&'a [(u32, u32)]>,
    id_keys: impl FnMut(u32) -> (Option<Vec<u8>>, Vec<u8>),
) -> HashMap<(u32, u32), Vec<(i32, i32)>> {
    shown_db_masks(
        hits.iter().map(|hit| {
            (
                hit.hit.q_idx,
                hit.hit.s_idx,
                (hit.hit.s_start - 1, hit.hit.s_end),
            )
        }),
        stored,
        id_keys,
    )
}

/// The subject masks that the pairwise rows of the HSPs `hsps` show in lower case, by (query,
/// subject rank), inclusive: [`shown_db_mask_runs`], each pair's runs its own.
pub(crate) fn shown_db_masks<'a>(
    hsps: impl IntoIterator<Item = (u32, u32, (usize, usize))>,
    stored: impl Fn(u32) -> Option<&'a [(u32, u32)]>,
    id_keys: impl FnMut(u32) -> (Option<Vec<u8>>, Vec<u8>),
) -> HashMap<(u32, u32), Vec<(i32, i32)>> {
    let shown = shown_db_mask_runs(hsps, stored, id_keys);
    shown
        .pairs()
        .map(|(pair, runs)| (pair, runs.to_vec()))
        .collect()
}

/// The subject masks that the pairwise rows of a masked database search show in lower case
/// ([`shown_db_mask_runs`]): the runs, inclusive, of each (query, subject rank) whose rows show
/// some, kept once for every row that shows them.
#[derive(Debug)]
pub(crate) struct ShownDbMasks {
    /// The number of each (query, rank) of the HSPs.
    pair_at: FxHashMap<(u32, u32), u32>,
    /// By pair number, the range in `runs` of the runs that the pair's rows show (an empty one
    /// where they show none).
    shown: Vec<(usize, usize)>,
    /// The runs of each pair whose stored masks meet its HSPs, one pair after another.
    runs: Vec<(i32, i32)>,
}

impl ShownDbMasks {
    /// The runs that the rows of the query `query` and the subject rank `rank` show, inclusive;
    /// none where they show no masks.
    pub(crate) fn get(&self, query: u32, rank: u32) -> &[(i32, i32)] {
        match self.pair_at.get(&(query, rank)) {
            Some(&pair) => self.of_pair(pair),
            None => &[],
        }
    }

    /// The runs that the rows of the pair numbered `pair` show.
    fn of_pair(&self, pair: u32) -> &[(i32, i32)] {
        let (from, to) = self.shown[pair as usize];
        &self.runs[from..to]
    }

    /// Each (query, rank) whose rows show masks, with its runs, in no order.
    fn pairs(&self) -> impl Iterator<Item = ((u32, u32), &[(i32, i32)])> {
        self.pair_at
            .iter()
            .map(|(&pair, &number)| (pair, self.of_pair(number)))
            .filter(|(_, runs)| !runs.is_empty())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1568-1601
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1046-1052 and 1247-1250
// Each query's map of NCBI's Seq-ids, as said at `shown_db_subject_masks`.
/// The subject masks that the pairwise rows of the HSPs `hsps` show in lower case, by (query,
/// subject rank), inclusive. `hsps` gives each HSP's query, subject rank and subject range
/// (`[offset, end)`, end one past the last letter) in the order of the hit lists: each subject's
/// stored masks (`stored`, by rank) that meet its HSPs with the query ([`shown_subject_masks`])
/// go under the first Seq-id of its [`subject_id_keys`] (`id_keys`, asked once for each rank of
/// a query whose rows show masks), and each row reads them by its Seq-align id. The keys are
/// numbered once, so each query's map is a list by number.
pub(crate) fn shown_db_mask_runs<'a>(
    hsps: impl IntoIterator<Item = (u32, u32, (usize, usize))>,
    stored: impl Fn(u32) -> Option<&'a [(u32, u32)]>,
    mut id_keys: impl FnMut(u32) -> (Option<Vec<u8>>, Vec<u8>),
) -> ShownDbMasks {
    let PairRanges {
        pair_at,
        pairs,
        ranges,
        starts,
    } = hsp_ranges_by_pair(hsps);
    // The runs of each pair: its rank's stored masks that meet its HSPs.
    let mut runs: Vec<(i32, i32)> = Vec::new();
    let mut shown: Vec<(usize, usize)> = pairs
        .iter()
        .zip(starts.windows(2))
        .map(|(&(_, rank), at)| {
            let from = runs.len();
            if let Some(masks) = stored(rank) {
                runs.extend(
                    shown_subject_masks(masks, &ranges[at[0]..at[1]])
                        .map(|(start, end)| (start as i32, end as i32 - 1)),
                );
            }
            (from, runs.len())
        })
        .collect();
    // The numbers of each rank's first Seq-id and Seq-align id: one number for each key.
    let mut numbers: FxHashMap<Vec<u8>, u32> = FxHashMap::default();
    let mut rank_numbers: FxHashMap<u32, (u32, u32)> = FxHashMap::default();
    // The pairs of each query together, each query's in the order of the rows.
    let mut order: Vec<u32> = (0..pairs.len() as u32).collect();
    order.sort_by_key(|&pair| pairs[pair as usize].0);
    // By number, the runs of the current query's last pair whose first Seq-id it is and whose
    // runs are not empty.
    let mut owner_runs: Vec<Option<(usize, usize)>> = Vec::new();
    let mut query_numbers: Vec<(u32, u32)> = Vec::new();
    for query_pairs in order.chunk_by(|&a, &b| pairs[a as usize].0 == pairs[b as usize].0) {
        // A query none of whose sequences' masks meet its HSPs shows none.
        if query_pairs.iter().all(|&pair| {
            let (from, to) = shown[pair as usize];
            from == to
        }) {
            continue;
        }
        query_numbers.clear();
        query_numbers.extend(query_pairs.iter().map(|&pair| {
            let rank = pairs[pair as usize].1;
            *rank_numbers.entry(rank).or_insert_with(|| {
                let (first, alignment) = id_keys(rank);
                let mut number = |key: Vec<u8>| {
                    let next = numbers.len() as u32;
                    *numbers.entry(key).or_insert(next)
                };
                let first = first.map(&mut number);
                let alignment = number(alignment);
                (first.unwrap_or(alignment), alignment)
            })
        }));
        owner_runs.resize(numbers.len(), None);
        for (&pair, &(first, _)) in query_pairs.iter().zip(&query_numbers) {
            let (from, to) = shown[pair as usize];
            if from < to {
                owner_runs[first as usize] = Some((from, to));
            }
        }
        // Each row reads the entry of its Seq-align id.
        for (&pair, &(_, alignment)) in query_pairs.iter().zip(&query_numbers) {
            shown[pair as usize] = owner_runs[alignment as usize].unwrap_or((0, 0));
        }
        for &(first, _) in &query_numbers {
            owner_runs[first as usize] = None;
        }
    }
    ShownDbMasks {
        pair_at,
        shown,
        runs,
    }
}

/// The pairs (query, subject rank) of the HSPs of [`shown_db_mask_runs`] and their HSPs' subject
/// ranges ([`hsp_ranges_by_pair`]).
struct PairRanges {
    /// The number of each pair: its place in `pairs`.
    pair_at: FxHashMap<(u32, u32), u32>,
    /// The pairs in the order of their first HSPs.
    pairs: Vec<(u32, u32)>,
    /// The HSPs' subject ranges by pair, each pair's in their order: those of pair `i` are
    /// `ranges[starts[i]..starts[i + 1]]`.
    ranges: Vec<(usize, usize)>,
    starts: Vec<usize>,
}

/// The pairs of the HSPs `hsps` ([`shown_db_mask_runs`]) and their subject ranges by pair.
fn hsp_ranges_by_pair(hsps: impl IntoIterator<Item = (u32, u32, (usize, usize))>) -> PairRanges {
    let hsps = hsps.into_iter();
    // Room for as many pairs as HSPs that the iterator promises.
    let room = hsps.size_hint().0;
    let mut pair_at: FxHashMap<(u32, u32), u32> =
        FxHashMap::with_capacity_and_hasher(room, Default::default());
    let mut pairs: Vec<(u32, u32)> = Vec::with_capacity(room);
    let mut hsp_pairs: Vec<(u32, (usize, usize))> = Vec::with_capacity(room);
    for (query, rank, range) in hsps {
        let pair = *pair_at.entry((query, rank)).or_insert_with(|| {
            pairs.push((query, rank));
            pairs.len() as u32 - 1
        });
        hsp_pairs.push((pair, range));
    }
    // A counting sort by pair, which keeps each pair's order: a pair's HSPs come together in
    // the hit lists, but nothing here needs that.
    let mut starts = vec![0; pairs.len()];
    for &(pair, _) in &hsp_pairs {
        starts[pair as usize] += 1;
    }
    let mut total = 0;
    for start in &mut starts {
        let count = *start;
        *start = total;
        total += count;
    }
    let mut next = starts.clone();
    starts.push(total);
    let mut ranges = vec![(0, 0); hsp_pairs.len()];
    for (pair, range) in hsp_pairs {
        let at = &mut next[pair as usize];
        ranges[*at] = range;
        *at += 1;
    }
    PairRanges {
        pair_at,
        pairs,
        ranges,
        starts,
    }
}

#[cfg(test)]
#[path = "db_mask_search_tests.rs"]
mod db_mask_search_tests;
