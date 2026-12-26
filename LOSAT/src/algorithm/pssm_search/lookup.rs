//! The lookup table of a PSSM search: the neighbouring words of each query position scored
//! against the position's PSSM rows (no exact-word rule), finalized into the table that blastp's
//! subject scan reads (`BlastAaLookupTable<BackboneCell>`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:83-100
//! NCBI's small backbone (`Uint2` cells, for queries below 65,534 letters) holds the same hits in
//! the same order as the large one; LOSAT keeps `Int4` cells (`BackboneCell`) for every length,
//! the table blastp's scan reads (`x_seed_fused::x_scan_two_hit`). Storage width only.

use super::rows::PssmRows;
use crate::algorithm::tblastx::lookup::{
    x_pv_words, BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL,
};
use crate::core::blast_util::BLASTAA_SIZE;

/// NCBI's `PV_ARRAY_BTS` (c++/include/algo/blast/core/blast_lookup.h:41-44): 32 presence bits per word.
const PV_ARRAY_BTS: usize = 5;
const PV_ARRAY_MASK: usize = 31;

/// The thin backbone (`lookup->thin_backbone`): for each word index the query offsets added to
/// it, in the order they were added. A table is indexed once per query (`build_pssm_lookup_in`);
/// makeprofiledb indexes every profile of a volume into one backbone, each at its offset in the
/// concatenated profiles (`query_bias`) and with its own threshold
/// (`makeprofiledb::rps_files`).
pub(crate) struct ThinBackbone {
    hits: WordHits,
    word_length: usize,
}

/// LOSAT_X_PSSMCELL: the memory of the chains of a finalized backbone (`XCellHits::blocks`,
/// emptied), which the backbone of the next volume of makeprofiledb takes
/// (`ThinBackbone::with_space`), so that a run writes the chains of all its volumes in the memory
/// of the longest ones. Empty with `LOSAT_X_PSSMCELL=0`.
// No NCBI counterpart: where LOSAT keeps the chains; it changes no value.
#[derive(Default)]
pub(crate) struct ChainSpace(Vec<i32>);

/// Where a thin backbone keeps the hits of each word index until `finalize`.
enum WordHits {
    /// `LOSAT_X_PSSMCELL` (on by default): the final table's cells (`XCellHits`).
    Cells(XCellHits),
    /// `LOSAT_X_PSSMCELL=0`: one chain per word index (NCBI's thin backbone, `BlastLookupAddWordHit`).
    Chains(Vec<Vec<i32>>),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:340-360
/// LOSAT_X_PSSMCELL: the hits of each word index in the cells of the final table (NCBI's large
/// backbone, `AaLookupBackboneCell`): the first `AA_HITS_PER_CELL` in the cell's entries as they
/// come, in the cell `BlastAaLookupFinalize` gives a word of that many hits. The next hit moves
/// them to the first block of the word's chain in `blocks`, which takes that word's later hits;
/// until `finalize` the cell of a chain holds where the chain's next hit goes (`x_spill_set`).
/// `finalize` keeps the cells as the table's backbone and moves the chains to the overflow array in
/// index order (`XCellHits::finalize`), the order of NCBI's loop over the thin backbone, so the
/// table is the one of NCBI's chains: the same counts, entries, cursors, overflow and presence
/// bits. NCBI's thin backbone holds a chain for every word index that has a hit (`blast_lookup.c`
/// 33-77), each grown by `realloc` and copied into the large backbone that `BlastAaLookupFinalize`
/// allocates; here a word of at most `AA_HITS_PER_CELL` hits has no chain, a block keeps its place
/// in `blocks` and a chain is never copied as it grows (no `realloc` per chain), and the backbone
/// is allocated once.
struct XCellHits {
    cells: Vec<BackboneCell>,
    /// The chains of the words of more than `AA_HITS_PER_CELL` hits, in blocks appended as the
    /// chains need them: block `j` of a chain (from 0) has `x_spill_size(j)` slots; every block
    /// but the first starts with `SPILL_LINK` slots holding the start of the chain's previous
    /// block (`x_spill_link`), and its other slots hold the chain's hits in the order they came
    /// (`x_spill_hits`).
    blocks: Vec<i32>,
}

/// The slots of a chain's first two blocks in `XCellHits::blocks`; every later block's size is
/// this doubled (`x_spill_size`), so every block's start is a multiple of it.
const SPILL_BLOCK: usize = 16;
/// The slots at the start of a chain's block after its first that hold the start of the chain's
/// previous block.
const SPILL_LINK: usize = 2;
/// The doublings of `SPILL_BLOCK` at which a chain's blocks stop growing: a block holds at most
/// `SPILL_BLOCK << SPILL_DOUBLINGS` slots (512 bytes), the bound of the free slots of a chain's
/// last block.
const SPILL_DOUBLINGS: usize = 3;
/// The count of a cell during the build whose chain's last block is its first; block `j` gives
/// `SPILL_COUNT + j` (`x_spill_set`), more than `AA_HITS_PER_CELL` either way.
const SPILL_COUNT: usize = AA_HITS_PER_CELL + 1;

/// `ilog2(BLASTAA_SIZE) + 1`: the bits of a letter in a word's index.
const CHARSIZE: usize = 5;

impl ThinBackbone {
    /// `BlastAaLookupTableNew`'s backbone over the word indexes of `word_length` letters of the
    /// 28-letter alphabet: by default one empty cell per index (`XCellHits`), with
    /// `LOSAT_X_PSSMCELL=0` one empty chain per index.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:225-247
    pub(crate) fn new(word_length: usize) -> Self {
        Self::new_in(word_length, crate::utils::xswitch::on("LOSAT_X_PSSMCELL"))
    }

    /// `new` with the hits kept in the final table's cells (`in_cells`, `LOSAT_X_PSSMCELL`) or in
    /// one chain per word index (`LOSAT_X_PSSMCELL=0`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:225-247
    fn new_in(word_length: usize, in_cells: bool) -> Self {
        let mut backbone_size = 0usize;
        for i in 0..word_length {
            backbone_size |= (BLASTAA_SIZE - 1) << (i * CHARSIZE);
        }
        backbone_size += 1;
        // Built through an iterator of this module rather than `vec![...; n]`, so that the PSSM
        // table shares no `SpecFromElem` instance with blastp's and tblastx's builders (design
        // §4.3: no generic helper shared with the default path).
        let hits = if in_cells {
            WordHits::Cells(XCellHits {
                cells: (0..backbone_size)
                    .map(|_| BackboneCell::default())
                    .collect(),
                blocks: Vec::new(),
            })
        } else {
            WordHits::Chains((0..backbone_size).map(|_| Vec::new()).collect())
        };
        ThinBackbone { hits, word_length }
    }

    /// The backbone, before its first word, with its chains written in the memory of `space`.
    // No NCBI counterpart: where LOSAT keeps the chains; it changes no value.
    pub(crate) fn with_space(mut self, space: ChainSpace) -> Self {
        if let WordHits::Cells(cells) = &mut self.hits {
            debug_assert!(cells.blocks.is_empty() && space.0.is_empty());
            cells.blocks = space.0;
        }
        self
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
        match &mut self.hits {
            WordHits::Cells(cells) => add_pssm_neighboring_words(
                cells,
                rows,
                word_length,
                CHARSIZE,
                threshold,
                query_bias,
                locations,
            ),
            WordHits::Chains(chains) => add_pssm_neighboring_words(
                chains,
                rows,
                word_length,
                CHARSIZE,
                threshold,
                query_bias,
                locations,
            ),
        }
    }

    /// `BlastAaLookupFinalize` with `eBackbone` of the backbone, for a table of `query_length`
    /// letters searched with `threshold` (the values the table keeps).
    pub(crate) fn finalize(
        self,
        query_length: usize,
        threshold: i32,
    ) -> BlastAaLookupTable<BackboneCell> {
        self.finalize_keeping_space(query_length, threshold).0
    }

    /// `finalize`, and the memory of the backbone's chains for the next backbone (`with_space`).
    pub(crate) fn finalize_keeping_space(
        self,
        query_length: usize,
        threshold: i32,
    ) -> (BlastAaLookupTable<BackboneCell>, ChainSpace) {
        let word_length = self.word_length;
        let mask = (1usize << (word_length * CHARSIZE)) - 1;
        finalize(self, query_length, word_length, CHARSIZE, mask, threshold)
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
/// `-in_pssm` (`algorithm::tblastn::in_pssm`).
pub(crate) fn build_pssm_lookup_in<R: PssmRows>(
    rows: &R,
    word_length: usize,
    threshold: i32,
    locations: &[(i64, i64)],
) -> BlastAaLookupTable<BackboneCell> {
    let mut thin = ThinBackbone::new(word_length);
    thin.add_pssm_words(rows, 0, i64::from(threshold), locations);
    thin.finalize(rows.len(), threshold)
}

/// `s_AddPSSMNeighboringWords` over the lookup segments `locations`, the offsets stored plus
/// `query_bias`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:623-658
fn add_pssm_neighboring_words<R: PssmRows, H: AddWordHit>(
    thin: &mut H,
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
                thin,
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
fn add_pssm_word_hits<R: PssmRows, H: AddWordHit>(
    thin: &mut H,
    rows: &R,
    (offset, query_bias): (usize, i32),
    wordsize: usize,
    charsize: usize,
    threshold: i64,
    row_max: &[i64],
) {
    let info = PssmNeighbors {
        rows,
        offset,
        stored_offset: offset as i32 + query_bias,
        wordsize,
        charsize,
        threshold,
        row_max,
    };
    let mut score = row_max[0];
    for &max in &row_max[1..wordsize] {
        score += max;
    }
    add_pssm_word_hits_core(thin, &info, score, 0, 0);
}

/// `s_AddPSSMWordHitsCore`: the recursion over the alphabet at each word position, keeping the
/// words whose exact score reaches the threshold.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:695-748
/// `info->matrix` is the PSSM from the word's first position (`matrix` advanced by `from`, then to
/// the offset), so `matrix[current_pos]` is the row of query position `offset + current_pos`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:33-77
/// NCBI keeps the letters chosen so far in `info->subject_word`, and `BlastLookupAddWordHit`
/// computes the index of the whole word for every hit (`ComputeTableIndex`: `index = (index <<
/// charsize) | letter` over its letters). Here `prefix` is that index over the letters before
/// `current_pos`, so each level adds its own letter and a hit gets the same index.
fn add_pssm_word_hits_core<R: PssmRows, H: AddWordHit>(
    thin: &mut H,
    info: &PssmNeighbors<'_, R>,
    score: i64,
    current_pos: usize,
    prefix: usize,
) {
    let score = score - info.row_max[current_pos];
    let row = info.rows.row(info.offset + current_pos);
    let base = prefix << info.charsize;
    if current_pos == info.wordsize - 1 {
        for (i, &cell) in row.iter().enumerate() {
            if score + i64::from(cell) >= info.threshold {
                thin.add_word_hit(base | i, info.stored_offset);
            }
        }
        return;
    }
    for (i, &cell) in row.iter().enumerate() {
        let cell = i64::from(cell);
        if score + cell >= info.threshold {
            add_pssm_word_hits_core(thin, info, score + cell, current_pos + 1, base | i);
        }
    }
}

/// What `BlastLookupAddWordHit` appends a hit to: the hits of each word index of a thin backbone,
/// in the order they are added.
trait AddWordHit {
    /// `query_offset` appended to the hits of the word index `index`.
    fn add_word_hit(&mut self, index: usize, query_offset: i32);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:33-77
/// LOSAT_X_PSSMCELL=0: NCBI's chain of the word's index (its allocated size and count are the
/// `Vec`'s; the offsets are the same).
impl AddWordHit for Vec<Vec<i32>> {
    #[inline]
    fn add_word_hit(&mut self, index: usize, query_offset: i32) {
        self[index].push(query_offset);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_lookup.c:33-77
/// LOSAT_X_PSSMCELL: the hit in the cell while it holds fewer than `AA_HITS_PER_CELL`; the
/// `AA_HITS_PER_CELL + 1`-th moves the cell's hits and itself to the first block of the word's
/// chain (`x_spill_first`); a later hit goes to the chain's next slot, or to a new block linked to
/// the chain's last one when that is full (`x_spill_next`). The cell of a chain holds that next
/// slot as its cursor and the low 32 bits of the end of the chain's last block as its third entry
/// (`x_spill_set`), so a hit of a word of more hits than its cell holds (most hits of a low
/// threshold) is one compare, one store and one increment of the cursor, and a chain is never
/// copied as it grows (no `realloc` per chain).
impl AddWordHit for XCellHits {
    #[inline]
    fn add_word_hit(&mut self, index: usize, query_offset: i32) {
        let cell = &mut self.cells[index];
        let used = cell.num_used as usize;
        if used > AA_HITS_PER_CELL {
            let slot = cell.cursor();
            // A block holds fewer than 2^32 slots, so the cursor is at the block's end when their
            // low 32 bits are equal.
            if slot as u32 != cell.entries[2] as u32 {
                self.blocks[slot] = query_offset;
                cell.set_cursor(slot + 1);
            } else {
                x_spill_next(&mut self.blocks, cell, query_offset);
            }
        } else if used < AA_HITS_PER_CELL {
            cell.entries[used] = query_offset;
            cell.num_used += 1;
        } else {
            x_spill_first(&mut self.blocks, cell, query_offset);
        }
    }
}

/// LOSAT_X_PSSMCELL: the slots of block `block` (from 0) of a chain: `SPILL_BLOCK` for the first
/// two, doubled every second block up to `SPILL_DOUBLINGS` doublings, so a chain of `n` hits takes
/// `O(log n)` blocks while they grow and the free slots of its last block stay below about half
/// its hits and below 512 bytes.
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
#[inline(always)]
fn x_spill_size(block: usize) -> usize {
    SPILL_BLOCK << (block / 2).min(SPILL_DOUBLINGS)
}

/// LOSAT_X_PSSMCELL: the slots before the first hit of block `block` of a chain (its link; none in
/// the chain's first block).
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
#[inline(always)]
fn x_spill_head(block: usize) -> usize {
    if block == 0 {
        0
    } else {
        SPILL_LINK
    }
}

/// LOSAT_X_PSSMCELL: the cell of a chain during the build whose last block is block `block` and
/// ends at slot `end` of `blocks`, and whose next hit goes to slot `next`: its count
/// `SPILL_COUNT + block`, its cursor `next` and its third entry the low 32 bits of `end`.
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
#[inline(always)]
fn x_spill_set(cell: &mut BackboneCell, block: usize, next: usize, end: usize) {
    cell.num_used = (SPILL_COUNT + block) as i32;
    cell.set_cursor(next);
    cell.entries[2] = end as u32 as i32;
}

/// LOSAT_X_PSSMCELL: the `AA_HITS_PER_CELL` hits of `cell` and `query_offset` moved to the first
/// block of the word's chain, appended to `blocks`.
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
#[cold]
#[inline(never)]
fn x_spill_first(blocks: &mut Vec<i32>, cell: &mut BackboneCell, query_offset: i32) {
    let start = x_spill_block(blocks, 0);
    blocks[start..start + AA_HITS_PER_CELL].copy_from_slice(&cell.entries);
    blocks[start + AA_HITS_PER_CELL] = query_offset;
    x_spill_set(
        cell,
        0,
        start + AA_HITS_PER_CELL + 1,
        start + x_spill_size(0),
    );
}

/// LOSAT_X_PSSMCELL: `query_offset` in a new block of the chain of `cell`, whose last block is
/// full, linked to that block.
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
#[cold]
#[inline(never)]
fn x_spill_next(blocks: &mut Vec<i32>, cell: &mut BackboneCell, query_offset: i32) {
    let block = cell.num_used as usize - SPILL_COUNT + 1;
    // The last block is full: the cursor is its end.
    let previous = cell.cursor() - x_spill_size(block - 1);
    let start = x_spill_block(blocks, block);
    x_spill_set_link(blocks, start, previous);
    blocks[start + SPILL_LINK] = query_offset;
    x_spill_set(
        cell,
        block,
        start + SPILL_LINK + 1,
        start + x_spill_size(block),
    );
}

/// LOSAT_X_PSSMCELL: the `x_spill_size(block)` slots of block `block` of a chain appended to
/// `blocks` as 0; returns their start, a multiple of `SPILL_BLOCK` as every block's length is.
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
fn x_spill_block(blocks: &mut Vec<i32>, block: usize) -> usize {
    let start = blocks.len();
    blocks.resize(start + x_spill_size(block), 0);
    start
}

/// LOSAT_X_PSSMCELL: `previous`, the start of the block before the block at `start` in its chain,
/// in that block's link (low 32 bits first).
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
fn x_spill_set_link(blocks: &mut [i32], start: usize, previous: usize) {
    let link = previous as u64;
    blocks[start] = link as u32 as i32;
    blocks[start + 1] = (link >> 32) as u32 as i32;
}

/// LOSAT_X_PSSMCELL: the start of the block before the block at `start` in its chain, which is not
/// the chain's first block (`x_spill_set_link`).
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
fn x_spill_link(blocks: &[i32], start: usize) -> usize {
    (u64::from(blocks[start] as u32) | (u64::from(blocks[start + 1] as u32) << 32)) as usize
}

/// LOSAT_X_PSSMCELL: the hits of the chain whose last block is block `last_block`, starts at
/// `last` and holds the hits before slot `next` of `blocks`, appended to `overflow` in the order
/// they came; returns their count. `path` is scratch space (the starts of the chain's blocks before
/// the last, last to first).
// No NCBI counterpart: where LOSAT keeps a chain (NCBI's chain is one `realloc`ed array).
fn x_spill_hits(
    blocks: &[i32],
    (last_block, last, next): (usize, usize, usize),
    path: &mut Vec<usize>,
    overflow: &mut Vec<i32>,
) -> usize {
    let before = overflow.len();
    let mut start = last;
    path.clear();
    for _ in 0..last_block {
        start = x_spill_link(blocks, start);
        path.push(start);
    }
    for (block, &start) in path.iter().rev().enumerate() {
        overflow
            .extend_from_slice(&blocks[start + x_spill_head(block)..start + x_spill_size(block)]);
    }
    overflow.extend_from_slice(&blocks[last + x_spill_head(last_block)..next]);
    overflow.len() - before
}

/// `BlastAaLookupFinalize` with the large backbone (`Int4` cells): the presence vector, the cells
/// with up to `AA_HITS_PER_CELL` hits in place, the others in the overflow array in index order
/// (`XCellHits::finalize`; `finalize_chains` with `LOSAT_X_PSSMCELL=0`), and the table's values.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
fn finalize(
    thin: ThinBackbone,
    query_length: usize,
    word_length: usize,
    charsize: usize,
    mask: usize,
    threshold: i32,
) -> (BlastAaLookupTable<BackboneCell>, ChainSpace) {
    let (
        Finalized {
            backbone,
            overflow,
            pv,
            longest_chain,
        },
        space,
    ) = match thin.hits {
        WordHits::Cells(cells) => cells.finalize(mask),
        WordHits::Chains(chains) => (finalize_chains(chains, mask), ChainSpace::default()),
    };
    let table = BlastAaLookupTable {
        backbone: backbone.into(),
        overflow: overflow.into(),
        pv,
        // One context, at offset 0 of the query.
        frame_bases: vec![0],
        num_contexts: 1,
        query_length: query_length as i32,
        word_length: word_length as i32,
        alphabet_size: BLASTAA_SIZE as i32,
        charsize: charsize as i32,
        mask: mask as i32,
        longest_chain: longest_chain as i32,
        threshold,
        // NCBI's PSSM table keeps no per-letter row maximum (`row_max` is the recursion's).
        row_max: Vec::new(),
    };
    (table, space)
}

/// The parts of a finalized table that depend on the hits: the backbone, the overflow array, the
/// presence vector and the longest chain.
struct Finalized {
    backbone: Vec<BackboneCell>,
    overflow: Vec<i32>,
    pv: Vec<u32>,
    longest_chain: usize,
}

/// `BlastAaLookupFinalize`'s loop over the thin backbone's chains (`LOSAT_X_PSSMCELL=0`): the
/// presence vector, the cells with up to `AA_HITS_PER_CELL` hits in place, the others in the
/// overflow array in index order.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:282-366
fn finalize_chains(chains: Vec<Vec<i32>>, mask: usize) -> Finalized {
    let backbone_size = chains.len();
    let mut overflow_cells_needed = 0usize;
    let mut longest_chain = 0usize;
    for chain in &chains {
        if chain.len() > AA_HITS_PER_CELL {
            overflow_cells_needed += chain.len();
        }
        longest_chain = longest_chain.max(chain.len());
    }
    // Built through an iterator of this module (see `ThinBackbone::new_in`).
    let mut backbone: Vec<BackboneCell> = (0..backbone_size)
        .map(|_| BackboneCell::default())
        .collect();
    let mut pv = vec![0u32; x_pv_words(backbone_size, mask)];
    let mut overflow = vec![0i32; overflow_cells_needed];
    let mut overflow_cursor = 0usize;
    for (i, chain) in chains.into_iter().enumerate() {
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
    Finalized {
        backbone,
        overflow,
        pv,
        longest_chain,
    }
}

impl XCellHits {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:327-360
    /// LOSAT_X_PSSMCELL: `BlastAaLookupFinalize` of the cells: the cells are the backbone; a cell
    /// of more than `AA_HITS_PER_CELL` hits gets its chain's length as its count, the chain's
    /// place in the overflow array as its cursor and 0 as its third entry, the chains placed in
    /// index order as NCBI's loop places them (`x_spill_hits`); the presence bit of every cell with
    /// a hit. The overflow array is reserved for every slot of `blocks` and cut to its length at
    /// the end. Returns the memory of `blocks` too.
    fn finalize(self, mask: usize) -> (Finalized, ChainSpace) {
        let XCellHits {
            cells: mut backbone,
            mut blocks,
        } = self;
        let mut overflow = Vec::with_capacity(blocks.len());
        let mut path = Vec::new();
        let mut pv = vec![0u32; x_pv_words(backbone.len(), mask)];
        let mut longest_chain = 0usize;
        let mut chains = 0usize;
        for (i, cell) in backbone.iter_mut().enumerate() {
            if cell.num_used == 0 {
                continue;
            }
            pv[i >> PV_ARRAY_BTS] |= 1u32 << (i & PV_ARRAY_MASK);
            let mut count = cell.num_used as usize;
            if count > AA_HITS_PER_CELL {
                let last_block = count - SPILL_COUNT;
                let next = cell.cursor();
                // The last block's end from its low 32 bits (`x_spill_set`): the block holds
                // fewer than 2^32 slots.
                let end = next + (cell.entries[2] as u32).wrapping_sub(next as u32) as usize;
                let last = end - x_spill_size(last_block);
                count = x_spill_hits(&blocks, (last_block, last, next), &mut path, &mut overflow);
                cell.num_used = count as i32;
                cell.set_cursor(overflow.len() - count);
                cell.entries[2] = 0;
                chains += 1;
            }
            longest_chain = longest_chain.max(count);
        }
        blocks.clear();
        overflow.shrink_to_fit();
        x_pssm_cell_count(chains);
        let table = Finalized {
            backbone,
            overflow,
            pv,
            longest_chain,
        };
        (table, ChainSpace(blocks))
    }
}

// No NCBI counterpart: counters (with the `xstats` feature) of the tables finalized from their
// cells (`LOSAT_X_PSSMCELL`) and of their chains, for the line at exit; they change no value.
static X_PSSMCELL_TABLES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_PSSMCELL_CHAINS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// LOSAT_X_PSSMCELL: counts (with the `xstats` feature) a table finalized from its cells, `chains`
/// of its words with more than `AA_HITS_PER_CELL` hits.
// No NCBI counterpart: adds to counters; it does not change any value NCBI computes.
fn x_pssm_cell_count(chains: usize) {
    crate::utils::xstats::add(&X_PSSMCELL_TABLES, 1);
    crate::utils::xstats::add(&X_PSSMCELL_CHAINS, chains as u64);
}

/// LOSAT_X_PSSMCELL: with LOSAT_X_STATS, the `[X_STATS] PSSMCELL tables=N chains=M` line at exit
/// (only when N is not zero): the PSSM lookup tables finalized from their cells and the words of
/// more than `AA_HITS_PER_CELL` hits among them; none with `LOSAT_X_PSSMCELL=0`. The line covers
/// psiblast, deltablast, tblastn `-in_pssm` and `-phi_pattern`; makeprofiledb exits before the
/// run's end reports (`cli/main_entry.rs`) and never prints it.
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(crate) fn x_pssm_cell_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_none() {
        return;
    }
    let tables = X_PSSMCELL_TABLES.load(std::sync::atomic::Ordering::Relaxed);
    let chains = X_PSSMCELL_CHAINS.load(std::sync::atomic::Ordering::Relaxed);
    if tables > 0 {
        crate::report::ostream::diag_line!("[X_STATS] PSSMCELL tables={tables} chains={chains}");
    }
}

#[cfg(test)]
#[path = "lookup_tests.rs"]
mod tests;
