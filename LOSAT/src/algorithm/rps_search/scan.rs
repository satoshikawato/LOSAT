//! The scan of a user query with the prebuilt lookup table of a profile volume
//! (`BlastRPSScanSubject`). NCBI puts the hits of up to 4,000,000 of a volume into buckets of
//! 2,048 concatenated rows; here a scan makes only the hits of a range of diagonals `q - s`, in the
//! same buckets and order (`RpsBuckets::fill`), so that several threads share a volume and each
//! holds few hits. `wordfinder.rs` says why the initial HSPs are NCBI's.
//!
//! The words of the query are looked up once for all the ranges that a worker searches in a row:
//! `RpsWordList` has the words that have hits left and the next hit of each, so that a range costs
//! a word without a hit in it one comparison.

use crate::seqdb::rps::{RPS_BUCKET_BITS, RPS_HITS_PER_CELL, RPS_WORDSIZE};

/// What a scan reads of a volume's table: its cells, overflow array and presence bits.
#[derive(Clone, Copy)]
pub(crate) struct RpsTable<'a> {
    pub(crate) cells: &'a [[i32; 4]],
    pub(crate) overflow: &'a [i32],
    pub(crate) pv: &'a [u64],
}

/// An entry of a bucket: the low `PLACE_BITS` bits of the hit's place, its diagonal less the range's
/// first one, below those of its query offset less the first one of the block's segment, which is
/// `2^SEGMENT_SHIFT` offsets.
pub(crate) const PLACE_BITS: u32 = 17;
const PLACE_MASK: u32 = (1 << PLACE_BITS) - 1;
const SEGMENT_SHIFT: u32 = u32::BITS - PLACE_BITS;

/// The entries of one block of a bucket: 4 KB.
pub(crate) const BLOCK_ENTRIES: usize = 1024;

/// One block of a bucket's entries.
type Block = Box<[u32; BLOCK_ENTRIES]>;

/// The last block of a bucket: its first `fill` entries, of the current segment.
struct Bucket {
    block: Block,
    fill: usize,
}

/// A block before the last one of its bucket, with the first query offset of its segment.
struct ClosedBlock {
    block: Block,
    fill: usize,
    s_base: u32,
}

/// One worker's buckets of hits, kept from scan to scan. A hit takes 4 bytes, where NCBI's
/// `BlastOffsetPair` takes 8: its place, which is what the word finder reads of every hit, and its
/// query offset; with its bucket they give its row (`RpsHits::query_offset`). At the first word of
/// a new segment every bucket's block is closed.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:197-208
#[derive(Default)]
pub(crate) struct RpsBuckets {
    /// The first row of the first bucket.
    first_row: u32,
    count: usize,
    /// The first query offset of the current segment.
    s_base: u32,
    /// At least `count` buckets.
    heads: Vec<Bucket>,
    /// The closed blocks of each of `heads`, in the order they were filled.
    chains: Vec<Vec<ClosedBlock>>,
    /// Blocks that no bucket holds.
    free: Vec<Block>,
    /// The hits held (up to one more for each word read).
    pub(crate) hits: usize,
}

/// The hits of one block (`RpsBuckets::drain`): its entries, the first row of their bucket and the
/// first query offset of their segment.
#[derive(Clone, Copy)]
pub(crate) struct RpsHits<'a> {
    pub(crate) entries: &'a [u32],
    pub(crate) q_base: u32,
    pub(crate) s_base: u32,
}

impl RpsHits<'_> {
    /// The row of the hit `entry`, whose query offset is `s_off`, of a range from the diagonal
    /// `first` on: the row of its bucket on its diagonal (the place's lost bits stand for more rows
    /// than a bucket has).
    #[inline(always)]
    pub(crate) fn query_offset(&self, entry: u32, s_off: u32, first: i32) -> u32 {
        let row = (first as u32).wrapping_add(entry).wrapping_add(s_off);
        self.q_base + (row.wrapping_sub(self.q_base) & PLACE_MASK)
    }
}

/// The place of an entry's query offset in its segment.
#[inline(always)]
pub(crate) fn s_place(entry: u32) -> u32 {
    entry >> PLACE_BITS
}

/// What `RpsWordList::make` takes of each word's hits: those from the diagonal `first` on, or with
/// `every` those of the `width` diagonals from `first`, `first + every`, `first + 2 * every`, ... on.
#[derive(Clone, Copy)]
pub(crate) struct RpsDiagonals {
    pub(crate) first: i32,
    pub(crate) width: i32,
    pub(crate) every: Option<i32>,
}

/// A run of hits of one word of the query, the next one apart: 16 bytes.
#[derive(Clone, Copy)]
struct ListedHits {
    /// The word's query offset.
    s: u32,
    /// The table's entry of the next hit, `i32::MAX` after the last one.
    entry: i32,
    /// The entries after it: these of the overflow array.
    next: u32,
    end: u32,
}

/// The hits that are left of the words of a query (or of a section of a long one), in the order of
/// the query, a word's in the order of its cell.
#[derive(Default)]
pub(crate) struct RpsWordList {
    words: Vec<ListedHits>,
    /// The range (its query's number and its own, `wordfinder::search_range`) before which all
    /// other hits have been read, so that it needs no list of its own.
    pub(crate) at: Option<(usize, usize)>,
}

impl RpsWordList {
    pub(crate) fn len(&self) -> usize {
        self.words.len()
    }

    /// The hits of the words `words` of `subject` that `of` asks for. The cells' lists are
    /// ascending (`rps_search::cell_check`); one that need not be is read whole, where the first
    /// diagonal is the query's first one and `of.every` is `None`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:472-550
    #[inline(never)]
    pub(crate) fn make(
        &mut self,
        table: &RpsTable<'_>,
        subject: &[u8],
        words: std::ops::Range<usize>,
        num_rows: usize,
        of: RpsDiagonals,
    ) {
        self.words.clear();
        let mut index = word_index_start(subject, words.start);
        for s in words {
            index = next_word_index(index, subject, s);
            let word = index as usize;
            if table.pv[word / 64] & (1u64 << (word % 64)) == 0 {
                continue;
            }
            let cell = &table.cells[word];
            // The entry of the diagonal's row (`entry_q_off` of it is the row).
            let mut zero = of.first + s as i32 + (RPS_WORDSIZE as i32 - 1);
            let Some(every) = of.every else {
                self.add(table.overflow, cell, s, zero, None);
                continue;
            };
            while zero < num_rows as i32 + (RPS_WORDSIZE as i32 - 1) {
                self.add(table.overflow, cell, s, zero, Some(zero + of.width));
                zero += every;
            }
        }
    }

    /// The hits of `cell`, the word at `s`, whose entries are from `zero` on and below `end`.
    #[inline(always)]
    fn add(&mut self, overflow: &[i32], cell: &[i32; 4], s: usize, zero: i32, end: Option<i32>) {
        let s = s as u32;
        if cell[0] <= RPS_HITS_PER_CELL {
            for &entry in &cell[1..=cell[0] as usize] {
                if entry >= zero && end.is_none_or(|end| entry < end) {
                    self.words.push(ListedHits {
                        s,
                        entry,
                        next: 0,
                        end: 0,
                    });
                }
            }
            return;
        }
        // The first hit is in the cell, the others in the overflow array.
        let start = cell[2] as usize / std::mem::size_of::<i32>();
        let run = &overflow[start..start + cell[0] as usize - 1];
        let last = end.map_or(run.len(), |end| run_start(run, end));
        let (entry, next) = if cell[1] >= zero {
            if end.is_some_and(|end| cell[1] >= end) {
                return;
            }
            (cell[1], 0)
        } else {
            let next = run_start(run, zero);
            if next >= last {
                return;
            }
            (run[next], next + 1)
        };
        self.words.push(ListedHits {
            s,
            entry,
            next: (start + next) as u32,
            end: (start + last) as u32,
        });
    }
}

impl RpsBuckets {
    /// Empty buckets for the rows `rows`.
    pub(crate) fn open(&mut self, rows: std::ops::Range<usize>) {
        let first_bucket = rows.start >> RPS_BUCKET_BITS;
        self.first_row = (first_bucket << RPS_BUCKET_BITS) as u32;
        self.count = rows.end.div_ceil(1 << RPS_BUCKET_BITS) - first_bucket;
        while self.heads.len() < self.count {
            let block = self.free.pop().unwrap_or_else(new_block);
            self.heads.push(Bucket { block, fill: 0 });
            self.chains.push(Vec::new());
        }
    }

    /// The hits of `list` from its word `from` on that lie on the diagonals `first..=first + last`
    /// (all hits where `last` is `u32::MAX`), each into the bucket of its row, as
    /// `BlastRPSScanSubject` appends them: the words in the order of the query, a word's hits in the
    /// order of its cell. Returns the place in the list after the last word read: its end, or an
    /// earlier one once the buckets hold `most_hits`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:422-436
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:472-550
    #[inline(never)]
    pub(crate) fn fill(
        &mut self,
        overflow: &[i32],
        list: &mut RpsWordList,
        from: usize,
        (first, last): (i32, u32),
        most_hits: usize,
    ) -> usize {
        // The table's entries of the first diagonal at the offset 0 and of the first row.
        let first_zero = first + (RPS_WORDSIZE as i32 - 1);
        let row_zero = self.first_row as i32 + (RPS_WORDSIZE as i32 - 1);
        for (at, word) in list.words.iter_mut().enumerate().skip(from) {
            let zero = first_zero + word.s as i32;
            let mut entry = word.entry;
            let mut place = entry.wrapping_sub(zero) as u32;
            if place > last {
                continue;
            }
            if word.s.wrapping_sub(self.s_base) >> SEGMENT_SHIFT != 0 {
                self.start_segment(word.s >> SEGMENT_SHIFT << SEGMENT_SHIFT);
            }
            let s_bits = (word.s - self.s_base) << PLACE_BITS;
            let heads = &mut self.heads[..self.count];
            let run = &overflow[word.next as usize..word.end as usize];
            let mut read = 0;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:422-436
            // (`s_AddToRPSBucket`)
            word.entry = loop {
                let bucket = (entry.wrapping_sub(row_zero) as u32 >> RPS_BUCKET_BITS) as usize;
                let head = &mut heads[bucket];
                if head.fill >= BLOCK_ENTRIES {
                    close_block(head, &mut self.chains[bucket], &mut self.free, self.s_base);
                }
                head.block[head.fill] = s_bits | (place & PLACE_MASK);
                head.fill += 1;
                if read == run.len() {
                    break i32::MAX;
                }
                entry = run[read];
                read += 1;
                place = entry.wrapping_sub(zero) as u32;
                if place > last {
                    break entry;
                }
            };
            word.next += read as u32;
            self.hits += read + 1;
            if self.hits >= most_hits {
                return at + 1;
            }
        }
        list.words.len()
    }

    /// The segment from the query offset `s_base` on.
    #[cold]
    #[inline(never)]
    fn start_segment(&mut self, s_base: u32) {
        for (head, chain) in self.heads.iter_mut().zip(&mut self.chains) {
            if head.fill > 0 {
                close_block(head, chain, &mut self.free, self.s_base);
            }
        }
        self.s_base = s_base;
    }

    /// The hits of every bucket, bucket by bucket, each bucket's in the order they were made; the
    /// buckets are empty after it.
    #[inline(always)]
    pub(crate) fn drain(&mut self, mut read: impl FnMut(RpsHits<'_>)) {
        let mut q_base = self.first_row;
        for (head, chain) in self.heads.iter_mut().zip(&mut self.chains).take(self.count) {
            for closed in chain.drain(..) {
                read(RpsHits {
                    entries: &closed.block[..closed.fill],
                    q_base,
                    s_base: closed.s_base,
                });
                self.free.push(closed.block);
            }
            if head.fill > 0 {
                read(RpsHits {
                    entries: &head.block[..head.fill],
                    q_base,
                    s_base: self.s_base,
                });
                head.fill = 0;
            }
            q_base += 1 << RPS_BUCKET_BITS;
        }
        self.hits = 0;
    }
}

fn new_block() -> Block {
    Box::new([0; BLOCK_ENTRIES])
}

/// A new block for `head`, whose entries, of the segment from `s_base` on, go to `chain`.
#[inline(never)]
fn close_block(
    head: &mut Bucket,
    chain: &mut Vec<ClosedBlock>,
    free: &mut Vec<Block>,
    s_base: u32,
) {
    let fresh = free.pop().unwrap_or_else(new_block);
    chain.push(ClosedBlock {
        block: std::mem::replace(&mut head.block, fresh),
        fill: std::mem::take(&mut head.fill),
        s_base,
    });
}

/// The first entry of the ascending `run` that is not before `zero`.
fn run_start(run: &[i32], zero: i32) -> usize {
    run.partition_point(|&entry| entry < zero)
}

/// `ComputeTableIndex` with `charsize` at `s_first`: the index of the letters of the word at
/// `s_first` but its last, which `next_word_index` completes.
#[inline(always)]
fn word_index_start(subject: &[u8], s_first: usize) -> i32 {
    let charsize = crate::seqdb::rps::RPS_CHARSIZE as i32;
    let letters = subject.iter().skip(s_first).take(RPS_WORDSIZE - 1);
    letters.fold(0, |index, &letter| (index << charsize) | i32::from(letter))
}

/// `ComputeTableIndexIncremental`: the index of the word at `s`, from the index before it (the
/// word's last letter in).
#[inline(always)]
fn next_word_index(index: i32, subject: &[u8], s: usize) -> i32 {
    let charsize = crate::seqdb::rps::RPS_CHARSIZE as i32;
    let mask = (crate::seqdb::rps::RPS_BACKBONE_SIZE - 1) as i32;
    ((index << charsize) | i32::from(subject[s + RPS_WORDSIZE - 1])) & mask
}

/// The number of words of a query of `letters` letters.
pub(crate) fn word_count(letters: usize) -> usize {
    (letters + 1).saturating_sub(RPS_WORDSIZE)
}

/// The table index of every word of `subject`, in the order of a scan of all of it.
pub(crate) fn subject_words(subject: &[u8]) -> impl Iterator<Item = usize> + '_ {
    let mut index = word_index_start(subject, 0);
    (0..word_count(subject.len())).map(move |s| {
        index = next_word_index(index, subject, s);
        index as usize
    })
}

/// NCBI's scans of `subject` (`BlastRPSScanSubject` with `max_hits`, 4,000,000): the word after
/// the last one of each. A scan stops before the word whose hits would pass `max_hits`, and the
/// next one starts there.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:472-550
pub(crate) fn ncbi_scans(table: &RpsTable<'_>, subject: &[u8], max_hits: i32) -> Vec<usize> {
    let mut ends = Vec::new();
    let mut total = 0;
    for (s, word) in subject_words(subject).enumerate() {
        if table.pv[word / 64] & (1u64 << (word % 64)) == 0 {
            continue;
        }
        let hits = table.cells[word][0];
        if hits > max_hits - total {
            ends.push(s);
            total = 0;
        }
        total += hits;
    }
    ends.push(word_count(subject.len()));
    ends
}

#[cfg(test)]
#[path = "scan_tests.rs"]
mod tests;
