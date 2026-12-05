//! The lookup table of a PSSM search: the neighbouring words of each query position scored
//! against the position's PSSM rows (no exact-word rule), finalized into the table that blastp's
//! subject scan reads (`BlastAaLookupTable<BackboneCell>`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:83-100
//! NCBI's small backbone (`Uint2` cells, for queries below 65,534 letters) holds the same hits in
//! the same order as the large one; LOSAT keeps `Int4` cells (`BackboneCell`) for every length,
//! the table blastp's scan reads (`x_seed_fused::x_scan_two_hit`). Storage width only.

use super::rows::PssmRows;
use crate::algorithm::tblastx::lookup::{BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL};
use crate::core::blast_util::BLASTAA_SIZE;

/// NCBI's `PV_ARRAY_BTS` (c++/include/algo/blast/core/blast_lookup.h:41-44): 32 presence bits per word.
const PV_ARRAY_BTS: usize = 5;
const PV_ARRAY_MASK: usize = 31;

/// The thin backbone (`lookup->thin_backbone`): for each word index the query offsets added to
/// it, in the order they were added. makeprofiledb indexes every profile of a volume into one
/// backbone, each at its offset in the concatenated profiles (`query_bias`) and with its own
/// threshold (`makeprofiledb::rps_files`); nearly every cell of that table holds a long chain,
/// which the thin backbone appends to with one load of its chain header. A search's table of one
/// query, most of whose cells hold a few hits, is built in place instead (`build_pssm_lookup_on`).
pub(crate) struct ThinBackbone {
    chains: Vec<Vec<i32>>,
    word_length: usize,
}

/// `ilog2(BLASTAA_SIZE) + 1`: the bits of a letter in a word's index.
const CHARSIZE: usize = 5;

/// The cells of a backbone of words of `word_length` letters (`backbone_size`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:225-232
fn backbone_size(word_length: usize) -> usize {
    let mut backbone_size = 0usize;
    for i in 0..word_length {
        backbone_size |= (BLASTAA_SIZE - 1) << (i * CHARSIZE);
    }
    backbone_size + 1
}

/// The final cells of a new table, all empty. Built through an iterator of this module (see
/// `ThinBackbone::new`).
fn new_backbone(backbone_size: usize) -> Vec<BackboneCell> {
    (0..backbone_size)
        .map(|_| BackboneCell::default())
        .collect()
}

/// The presence bits of a new table of `backbone_size` cells, all clear.
fn new_pv(backbone_size: usize) -> Vec<u32> {
    vec![0u32; (backbone_size >> PV_ARRAY_BTS) + 1]
}

impl ThinBackbone {
    /// `BlastAaLookupTableNew`'s backbone: one empty chain per word index of `word_length`
    /// letters of the 28-letter alphabet.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:225-247
    pub(crate) fn new(word_length: usize) -> Self {
        ThinBackbone {
            // Built through an iterator of this module rather than `vec![...; n]`, so that the PSSM
            // table shares no `SpecFromElem` instance with blastp's and tblastx's builders (design
            // §4.3: no generic helper shared with the default path).
            chains: (0..backbone_size(word_length))
                .map(|_| Vec::new())
                .collect(),
            word_length,
        }
    }

    /// `BlastAaLookupIndexQuery` of a PSSM (`s_AddPSSMNeighboringWords`): the words of `rows`
    /// over the lookup segments `locations`, each stored at its offset plus `query_bias`, kept
    /// when their score reaches `threshold` (`lookup->threshold`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:413-426
    /// NCBI's threshold and the recursion's sums are `Int4`. A search's threshold is an `Int4` and
    /// its PSSM scores stay within `BLAST_SCORE_MIN..=BLAST_SCORE_MAX` (`in_pssm`, the PSSM engine),
    /// so their sums never leave `Int4`; makeprofiledb's profiles may hold any `Int4` score and
    /// its scaled threshold any value, where NCBI's sums overflow and its threshold's conversion
    /// is undefined: LOSAT adds and compares in 64 bits, the mathematical values (a proposed
    /// exception of `PD-LOSAT-NCBI-DEFECTS`, psiblast line DECISIONS 80).
    pub(crate) fn add_pssm_words<R: PssmRows>(
        &mut self,
        rows: &R,
        query_bias: i32,
        threshold: i64,
        locations: &[(i64, i64)],
    ) {
        let word_length = self.word_length;
        add_pssm_neighboring_words(
            self,
            rows,
            word_length,
            CHARSIZE,
            threshold,
            query_bias,
            locations,
        );
    }

    /// `BlastAaLookupFinalize` with `eBackbone` of the backbone, for a table of `query_length`
    /// letters searched with `threshold` (the values the table keeps).
    pub(crate) fn finalize(
        self,
        query_length: usize,
        threshold: i32,
    ) -> BlastAaLookupTable<BackboneCell> {
        finalize(self, query_length, threshold)
    }
}

/// What the recursion of `s_AddPSSMWordHitsCore` reads (`NeighborInfo`).
struct PssmNeighbors<'a, R: PssmRows> {
    rows: &'a R,
    /// The row of the word's first letter in `rows`.
    offset: usize,
    /// The offset stored for the word (`info->query_bias`: the offset plus the query's bias).
    stored_offset: i32,
    wordsize: usize,
    charsize: usize,
    threshold: i64,
    /// `row_max` of the word's `wordsize` positions.
    row_max: &'a [i64],
    subject_word: [u8; 32],
}

/// The lookup table of `rows` for a query of one context (offset 0) indexed whole: NCBI's
/// `BlastAaLookupTableNew`, `s_AddPSSMNeighboringWords` over the lookup segment `[0, len - 1]`
/// and `BlastAaLookupFinalize`. `threshold` is `opt->threshold` cast to `Int4`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:236-247
#[cfg(test)]
pub(crate) fn build_pssm_lookup<R: PssmRows>(
    rows: &R,
    word_length: usize,
    threshold: i32,
) -> BlastAaLookupTable<BackboneCell> {
    build_pssm_lookup_in(rows, word_length, threshold, &[(0, rows.len() as i64 - 1)])
}

/// `build_pssm_lookup` over the lookup segments `locations` (NCBI's `lookup_segments`, inclusive
/// `[left, right]` ranges of query offsets; one with `left > right` adds no word): the
/// complement of the query's filtering locations, whose masks (`-seg`, `-lcase_masking`, also
/// with `-soft_masking true`) keep words out of the table: psiblast's PSSM searches
/// (`blastp::blast_engine::pssm_hooks::pssm_lookup`, blastp's lookup segments) and tblastn
/// `-in_pssm` (`algorithm::tblastn::in_pssm`). Built on new vectors ([`build_pssm_lookup_on`]).
pub(crate) fn build_pssm_lookup_in<R: PssmRows>(
    rows: &R,
    word_length: usize,
    threshold: i32,
    locations: &[(i64, i64)],
) -> BlastAaLookupTable<BackboneCell> {
    build_pssm_lookup_on(
        PssmTableVectors::default(),
        rows,
        word_length,
        threshold,
        locations,
    )
}

/// [`build_pssm_lookup_in`] on the vectors of an earlier table (`vectors`, [`PssmTableVectors`]),
/// which the build refills: the table of each round of a query's PSSM searches, on its round
/// driver's vectors (`PssmTableSpare`).
///
/// The table is NCBI's (the same cells, presence bits and overflow array, in the same order);
/// its build is LOSAT's ([`InPlaceTable`]): the hits go to their final cells as they are added,
/// so the build makes no thin backbone (a chain header per cell, 684,960 bytes for words of three
/// letters, and a chain of its own for each cell with a hit, freed again at its end).
pub(crate) fn build_pssm_lookup_on<R: PssmRows>(
    vectors: PssmTableVectors,
    rows: &R,
    word_length: usize,
    threshold: i32,
    locations: &[(i64, i64)],
) -> BlastAaLookupTable<BackboneCell> {
    let mut table = InPlaceTable::on(vectors, backbone_size(word_length));
    add_pssm_neighboring_words(
        &mut table,
        rows,
        word_length,
        CHARSIZE,
        i64::from(threshold),
        0,
        locations,
    );
    table.finalize(rows.len(), word_length, threshold)
}

/// Where `BlastLookupAddWordHit` stores a word's hit (the offset of the query position it
/// neighbours, at the word's index): makeprofiledb's thin backbone ([`ThinBackbone`]), or a
/// search's table built in place ([`InPlaceTable`]).
trait WordHits {
    fn add_word_hit(&mut self, index: usize, query_offset: i32);
}

impl WordHits for ThinBackbone {
    /// NCBI's chain header (its allocated size and count) is the `Vec`'s; the offsets are the
    /// same.
    #[inline(always)]
    fn add_word_hit(&mut self, index: usize, query_offset: i32) {
        self.chains[index].push(query_offset);
    }
}

/// The vectors of a search's PSSM table (its cells, presence bits and overflow array), which a
/// later build refills ([`build_pssm_lookup_on`]). The default holds none: the build then makes
/// them.
#[derive(Default)]
pub(crate) struct PssmTableVectors {
    backbone: Vec<BackboneCell>,
    pv: Vec<u32>,
    overflow: Vec<i32>,
}

impl PssmTableVectors {
    /// The vectors of `table`, a table of [`build_pssm_lookup_on`], for the next build.
    pub(crate) fn of_table(table: BlastAaLookupTable<BackboneCell>) -> Self {
        let BlastAaLookupTable {
            backbone,
            pv,
            overflow,
            ..
        } = table;
        PssmTableVectors {
            backbone,
            pv,
            overflow,
        }
    }

    /// Ready for a table of `backbone_size` cells: every cell empty and every presence bit clear.
    /// The cells that the last table used are those of its presence bits, which are cleared one
    /// by one (the other cells were never written, so the build touches no page that the last
    /// table did not); vectors of another size (none yet) are replaced by new ones.
    fn reset(&mut self, backbone_size: usize) {
        self.overflow.clear();
        if self.backbone.len() != backbone_size {
            // The old vectors go before the new ones are made.
            self.backbone = Vec::new();
            self.pv = Vec::new();
            self.backbone = new_backbone(backbone_size);
            self.pv = new_pv(backbone_size);
            return;
        }
        for (word, bits) in self.pv.iter_mut().enumerate() {
            let mut bits = std::mem::take(bits);
            while bits != 0 {
                self.backbone[(word << PV_ARRAY_BTS) | bits.trailing_zeros() as usize] =
                    BackboneCell::default();
                bits &= bits - 1;
            }
        }
    }
}

/// The vectors of a query's PSSM tables that its round driver keeps from one round's search to
/// the next (`blastp::blast_engine::psi_round`, [`RoundTables`]): a round's table is built on the
/// vectors of the round before ([`build_pssm_lookup_on`]), so the rounds after the first make no
/// table of their own, and where a round's table lies in memory does not depend on what the
/// searches before it left there. No NCBI counterpart (NCBI builds and frees a table per round):
/// memory only; the tables are the same.
#[derive(Default)]
pub(crate) struct PssmTableSpare(std::sync::Mutex<Option<PssmTableVectors>>);

impl PssmTableSpare {
    /// The vectors kept, or none (the build then makes them).
    pub(crate) fn take(&self) -> PssmTableVectors {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take()
            .unwrap_or_default()
    }

    /// The vectors of `table` (a table of [`build_pssm_lookup_on`]), kept for the next round's.
    pub(crate) fn give(&self, table: BlastAaLookupTable<BackboneCell>) {
        *self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) =
            Some(PssmTableVectors::of_table(table));
    }
}

impl std::fmt::Debug for PssmTableSpare {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("PssmTableSpare")
    }
}

/// What a round's PSSM search has of its round driver's table vectors
/// (`ResolvedBlastpArgs::round_tables`).
#[derive(Debug, Clone)]
pub(crate) struct RoundTables {
    /// The round driver's vectors, on which the round's table is built.
    pub(crate) spare: std::sync::Arc<PssmTableSpare>,
    /// Whether a later round of the query may run: the search then gives its table's vectors
    /// back after its preliminary stage, after which nothing of the search reads the table;
    /// otherwise the table is freed there.
    pub(crate) keep: bool,
}

/// The count that a cell of more than `AA_HITS_PER_CELL` hits holds while its table is built in
/// place: its hits are then in its spill chain, whose id its cursor holds ([`InPlaceTable`]).
const SPILLED: i32 = AA_HITS_PER_CELL as i32 + 1;

/// A search's PSSM table built in place: each hit goes to its word's final cell (and the cell's
/// presence bit is set) as it is added. A cell keeps its first `AA_HITS_PER_CELL` hits; its next
/// hit moves them to a spill chain of its own (the cell's count `SPILLED`, its cursor the chain's
/// id), where the later hits go; `finalize` moves the spill chains to the overflow array in index
/// order. NCBI's `BlastLookupAddWordHit` appends to a thin backbone's chain and
/// `BlastAaLookupFinalize` copies the chains to the cells: the cells, presence bits and overflow
/// array are the same.
struct InPlaceTable {
    vectors: PssmTableVectors,
    /// The hits of the cells of more than `AA_HITS_PER_CELL` hits, in the order they were added,
    /// by the id in their cell's cursor.
    spills: Vec<Vec<i32>>,
}

impl InPlaceTable {
    /// The table on `vectors`, ready for a table of `backbone_size` cells
    /// (`PssmTableVectors::reset`).
    fn on(mut vectors: PssmTableVectors, backbone_size: usize) -> Self {
        vectors.reset(backbone_size);
        InPlaceTable {
            vectors,
            spills: Vec::new(),
        }
    }

    /// `BlastAaLookupFinalize` with the large backbone of the table built in place: each spilled
    /// cell's chain appended to the overflow array in index order (its count and cursor set), and
    /// `longest_chain`. The spill chains are freed.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
    fn finalize(
        self,
        query_length: usize,
        word_length: usize,
        threshold: i32,
    ) -> BlastAaLookupTable<BackboneCell> {
        let InPlaceTable {
            vectors:
                PssmTableVectors {
                    mut backbone,
                    pv,
                    mut overflow,
                },
            spills,
        } = self;
        let overflow_cells_needed: usize = spills.iter().map(Vec::len).sum();
        if overflow.capacity() < overflow_cells_needed {
            // A new array rather than a grown one (nothing of the old one is copied), made after
            // the old one (empty since `PssmTableVectors::reset`) is freed.
            overflow.shrink_to_fit();
            overflow.reserve_exact(overflow_cells_needed);
        }
        let mut longest_chain = 0usize;
        for (word, &bits) in pv.iter().enumerate() {
            let mut bits = bits;
            while bits != 0 {
                let cell = &mut backbone[(word << PV_ARRAY_BTS) | bits.trailing_zeros() as usize];
                bits &= bits - 1;
                if cell.num_used != SPILLED {
                    longest_chain = longest_chain.max(cell.num_used as usize);
                    continue;
                }
                let chain = &spills[cell.cursor()];
                cell.num_used = chain.len() as i32;
                cell.set_cursor(overflow.len());
                overflow.extend_from_slice(chain);
                longest_chain = longest_chain.max(chain.len());
            }
        }
        drop(spills);
        table_of(
            (backbone, overflow, pv),
            query_length,
            word_length,
            longest_chain,
            threshold,
        )
    }
}

impl WordHits for InPlaceTable {
    #[inline(always)]
    fn add_word_hit(&mut self, index: usize, query_offset: i32) {
        let cell = &mut self.vectors.backbone[index];
        let used = cell.num_used as usize;
        if used < AA_HITS_PER_CELL {
            if used == 0 {
                self.vectors.pv[index >> PV_ARRAY_BTS] |= 1u32 << (index & PV_ARRAY_MASK);
            }
            cell.entries[used] = query_offset;
            cell.num_used += 1;
        } else if used == AA_HITS_PER_CELL {
            let mut chain = Vec::with_capacity(2 * (AA_HITS_PER_CELL + 1));
            chain.extend_from_slice(&cell.entries);
            chain.push(query_offset);
            // The cell as NCBI's final cell of an overflowing chain: the cursor and 0.
            cell.entries = [0; AA_HITS_PER_CELL];
            cell.set_cursor(self.spills.len());
            cell.num_used = SPILLED;
            self.spills.push(chain);
        } else {
            self.spills[cell.cursor()].push(query_offset);
        }
    }
}

/// `s_AddPSSMNeighboringWords` over the lookup segments `locations`, the offsets stored plus
/// `query_bias`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:623-658
fn add_pssm_neighboring_words<R: PssmRows, S: WordHits>(
    sink: &mut S,
    rows: &R,
    wordsize: usize,
    charsize: usize,
    threshold: i64,
    query_bias: i32,
    locations: &[(i64, i64)],
) {
    let row_max_of = |pos: usize| -> i64 {
        let row = rows.row(pos);
        let mut max = row[0];
        for &score in &row[1..BLASTAA_SIZE] {
            max = max.max(score);
        }
        i64::from(max)
    };
    let mut row_max = vec![0i64; wordsize];
    for &(from, right) in locations {
        let to = right - wordsize as i64 + 1;
        if to < from {
            continue;
        }
        let (from, to) = (from as usize, to as usize);
        for (i, slot) in row_max.iter_mut().enumerate().take(wordsize - 1) {
            *slot = row_max_of(from + i);
        }
        for offset in from..=to {
            row_max[wordsize - 1] = row_max_of(offset + wordsize - 1);
            add_pssm_word_hits(
                sink,
                rows,
                (offset, query_bias),
                wordsize,
                charsize,
                threshold,
                &row_max,
            );
            for i in 0..wordsize - 1 {
                row_max[i] = row_max[i + 1];
            }
        }
    }
}

/// `s_AddPSSMWordHits` of the word at `offset` of `rows`, stored at `offset + query_bias`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:681-693
fn add_pssm_word_hits<R: PssmRows, S: WordHits>(
    sink: &mut S,
    rows: &R,
    (offset, query_bias): (usize, i32),
    wordsize: usize,
    charsize: usize,
    threshold: i64,
    row_max: &[i64],
) {
    let mut info = PssmNeighbors {
        rows,
        offset,
        stored_offset: offset as i32 + query_bias,
        wordsize,
        charsize,
        threshold,
        row_max,
        subject_word: [0; 32],
    };
    let mut score = row_max[0];
    for &max in &row_max[1..wordsize] {
        score += max;
    }
    add_pssm_word_hits_core(sink, &mut info, score, 0);
}

/// `s_AddPSSMWordHitsCore`: the recursion over the alphabet at each word position, keeping the
/// words whose exact score reaches the threshold.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:695-748
/// `info->matrix` is the PSSM from the word's first position (`matrix` advanced by `from`, then to
/// the offset), so `matrix[current_pos]` is the row of query position `offset + current_pos`.
fn add_pssm_word_hits_core<R: PssmRows, S: WordHits>(
    sink: &mut S,
    info: &mut PssmNeighbors<'_, R>,
    score: i64,
    current_pos: usize,
) {
    let score = score - info.row_max[current_pos];
    let row = info.rows.row(info.offset + current_pos);
    if current_pos == info.wordsize - 1 {
        for (i, &cell) in row.iter().enumerate() {
            if score + i64::from(cell) >= info.threshold {
                info.subject_word[current_pos] = i as u8;
                blast_lookup_add_word_hit(
                    sink,
                    info.wordsize,
                    info.charsize,
                    &info.subject_word,
                    info.stored_offset,
                );
            }
        }
        return;
    }
    for (i, &cell) in row.iter().enumerate() {
        let cell = i64::from(cell);
        if score + cell >= info.threshold {
            info.subject_word[current_pos] = i as u8;
            add_pssm_word_hits_core(sink, info, score + cell, current_pos + 1);
        }
    }
}

/// `BlastLookupAddWordHit`: the offset added at the word's index ([`WordHits`]).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:33-77
fn blast_lookup_add_word_hit<S: WordHits>(
    sink: &mut S,
    wordsize: usize,
    charsize: usize,
    seq: &[u8],
    query_offset: i32,
) {
    let mut index = 0usize;
    for &residue in &seq[..wordsize] {
        index = (index << charsize) | residue as usize;
    }
    sink.add_word_hit(index, query_offset);
}

/// `BlastAaLookupFinalize` with the large backbone (`Int4` cells) of a thin backbone: the
/// presence vector, the cells with up to `AA_HITS_PER_CELL` hits in place, the others in the
/// overflow array in index order.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
fn finalize(
    thin: ThinBackbone,
    query_length: usize,
    threshold: i32,
) -> BlastAaLookupTable<BackboneCell> {
    let word_length = thin.word_length;
    let backbone_size = thin.chains.len();
    let mut overflow_cells_needed = 0usize;
    let mut longest_chain = 0usize;
    for chain in &thin.chains {
        if chain.len() > AA_HITS_PER_CELL {
            overflow_cells_needed += chain.len();
        }
        longest_chain = longest_chain.max(chain.len());
    }
    let mut backbone = new_backbone(backbone_size);
    let mut pv = new_pv(backbone_size);
    let mut overflow = vec![0i32; overflow_cells_needed];
    let mut overflow_cursor = 0usize;
    for (i, chain) in thin.chains.into_iter().enumerate() {
        if chain.is_empty() {
            continue;
        }
        pv[i >> PV_ARRAY_BTS] |= 1u32 << (i & PV_ARRAY_MASK);
        backbone[i].num_used = chain.len() as i32;
        if chain.len() <= AA_HITS_PER_CELL {
            backbone[i].entries[..chain.len()].copy_from_slice(&chain);
        } else {
            backbone[i].set_cursor(overflow_cursor);
            overflow[overflow_cursor..overflow_cursor + chain.len()].copy_from_slice(&chain);
            overflow_cursor += chain.len();
        }
    }
    table_of(
        (backbone, overflow, pv),
        query_length,
        word_length,
        longest_chain,
        threshold,
    )
}

/// The table of words of `word_length` letters of one context (offset 0 of a query of
/// `query_length` letters) with its cells, overflow array and presence bits, searched with
/// `threshold`.
fn table_of(
    (backbone, overflow, pv): (Vec<BackboneCell>, Vec<i32>, Vec<u32>),
    query_length: usize,
    word_length: usize,
    longest_chain: usize,
    threshold: i32,
) -> BlastAaLookupTable<BackboneCell> {
    let mask = (1usize << (word_length * CHARSIZE)) - 1;
    BlastAaLookupTable {
        backbone,
        overflow,
        pv,
        // One context, at offset 0 of the query.
        frame_bases: vec![0],
        num_contexts: 1,
        query_length: query_length as i32,
        word_length: word_length as i32,
        alphabet_size: BLASTAA_SIZE as i32,
        charsize: CHARSIZE as i32,
        mask: mask as i32,
        longest_chain: longest_chain as i32,
        threshold,
        // NCBI's PSSM table keeps no per-letter row maximum (`row_max` is the recursion's).
        row_max: Vec::new(),
    }
}

#[cfg(test)]
#[path = "lookup_tests.rs"]
mod tests;
