//! The scan of a user query with the prebuilt lookup table of a profile volume
//! (`BlastRPSScanSubject`). NCBI puts the hits of up to 4,000,000 of a volume into buckets of
//! 2,048 concatenated rows; here a scan makes the hits of a window of diagonals `q - s` only, in
//! buckets of 2,048 diagonals (`RpsBuckets::fill`), so that several threads share a volume and
//! each holds few hits. `wordfinder.rs` says why the initial HSPs are NCBI's. Where
//! diagonals share table entries too closely for that, the same function makes every hit of a scan
//! in NCBI's own buckets of rows.

use crate::core::subject_split::MAX_DBSEQ_LEN;
use crate::seqdb::rps::{RPS_BUCKET_BITS, RPS_HITS_PER_CELL, RPS_WORDSIZE};

/// What a scan reads of a volume's table: its cells, overflow array and presence bits.
#[derive(Clone, Copy)]
pub(crate) struct RpsTable<'a> {
    pub(crate) cells: &'a [[i32; 4]],
    pub(crate) overflow: &'a [i32],
    pub(crate) pv: &'a [u64],
}

/// The bits of a hit's place inside its bucket; an entry's other bits are its query offset's low
/// ones (`RpsBuckets`).
const BUCKET_BITS: u32 = RPS_BUCKET_BITS;
const BUCKET_MASK: u32 = (1 << BUCKET_BITS) - 1;

/// The bits of a query offset that an entry holds: a segment is `2^SEGMENT_SHIFT` offsets.
const SEGMENT_SHIFT: u32 = u32::BITS - BUCKET_BITS;

/// The segments of the longest query that one scan reads (a longer one is cut into chunks).
const SEGMENTS: usize = (MAX_DBSEQ_LEN >> SEGMENT_SHIFT) + 1;

/// The entries of one block of a bucket: 4 KB.
pub(crate) const BLOCK_ENTRIES: usize = 1024;

/// One block of a bucket's entries: `BLOCK_ENTRIES` of them, or none before the first hit.
type Block = Box<[u32]>;

/// The hits of one bucket and one segment: its last block, `fill` entries of it, and the full
/// blocks before it.
#[derive(Default)]
struct Bucket {
    block: Block,
    fill: usize,
}

/// One worker's buckets of hits, kept from scan to scan. A hit takes 4 bytes, where NCBI's
/// `BlastOffsetPair` takes 8: its place in the bucket (`BUCKET_BITS` bits) and the low bits of its
/// query offset; the offsets of each segment have buckets of their own, so every offset reads back
/// whole. A bucket's block is taken at its first hit.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:197-208
#[derive(Default)]
pub(crate) struct RpsBuckets {
    /// The buckets of one segment.
    count: usize,
    /// `count` buckets for each segment, segment after segment.
    heads: Vec<Bucket>,
    /// The full blocks of each of `heads`, in the order they were filled.
    chains: Vec<Vec<Block>>,
    /// Blocks that no bucket holds.
    free: Vec<Block>,
}

/// The hits of one block (`RpsBuckets::drain`): its entries, their bucket and the first query
/// offset of their segment.
pub(crate) struct RpsHits<'a> {
    pub(crate) entries: &'a [u32],
    pub(crate) bucket: usize,
    pub(crate) s_base: u32,
}

/// The place of an entry's hit in its bucket.
#[inline(always)]
pub(crate) fn place(entry: u32) -> u32 {
    entry & BUCKET_MASK
}

/// The place of an entry's query offset in its segment.
#[inline(always)]
pub(crate) fn s_place(entry: u32) -> u32 {
    entry >> BUCKET_BITS
}

/// The words whose place in their cells' lists `RpsCursors` keeps.
const KEPT_CURSORS: usize = 1 << 18;

/// Where each word of a query stands in its cell's overflow run after a window of diagonals: the
/// entry at which the next window starts, so that a worker that goes on with the next range of a
/// query's diagonals searches no list. Words past `KEPT_CURSORS` are searched every time.
#[derive(Default)]
pub(crate) struct RpsCursors {
    next: Vec<u32>,
    /// The range (its query's number and its own, `wordfinder::search_range`) whose windows start
    /// at `next`.
    pub(crate) at: Option<(usize, usize)>,
}

impl RpsCursors {
    /// Room for the words of a query of `words` words.
    pub(crate) fn prepare(&mut self, words: usize) {
        let kept = words.min(KEPT_CURSORS);
        if self.next.len() < kept {
            self.next.resize(kept, 0);
        }
    }
}

/// One call of `RpsBuckets::fill`: the words `from..end` of the query, the window's first diagonal
/// (its first row where the buckets are of rows) and the number of hits at which it may stop.
pub(crate) struct RpsWindow {
    pub(crate) from: usize,
    pub(crate) end: usize,
    pub(crate) first: i32,
    pub(crate) most_hits: usize,
    /// Whether `RpsCursors::next` holds where the words' lists reach this window.
    pub(crate) known: bool,
}

impl RpsBuckets {
    /// `count` empty buckets of 2,048 diagonals or rows.
    pub(crate) fn open(&mut self, count: usize) {
        self.count = count;
        let heads = count * SEGMENTS;
        if self.heads.len() < heads {
            self.heads.resize_with(heads, Bucket::default);
            self.chains.resize_with(heads, Vec::new);
        }
    }

    /// The hits of the window's words that lie in the buckets from `window.first` on, each word's
    /// into the bucket of its diagonal `q - s` (of its row `q` with `BY_ROW`), as
    /// `BlastRPSScanSubject` appends them to the bucket of their row: the words in the order of the
    /// query, a word's hits in the order of its cell. Returns the word after the last one read:
    /// `window.end`, or an earlier one once `most_hits` were made.
    ///
    /// The cells' lists are ascending (`rps_search::cell_check`), so a word's hits in a window of
    /// diagonals are one run of its list. With `BY_ROW` the lists may be in any order.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:422-436
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:472-550
    #[inline(always)]
    pub(crate) fn fill<const BY_ROW: bool>(
        &mut self,
        table: &RpsTable<'_>,
        subject: &[u8],
        window: &RpsWindow,
        cursors: &mut RpsCursors,
    ) -> usize {
        let count = self.count;
        let cursors = &mut cursors.next[..];
        let mut hits = 0usize;
        let mut index = word_index_start(subject, window.from);
        for s in window.from..window.end {
            index = next_word_index(index, subject, s);
            let word = index as usize;
            if table.pv[word / 64] & (1u64 << (word % 64)) == 0 {
                continue;
            }
            let cell = &table.cells[word];
            // The entry of the window's first position (`entry_q_off` of it is the position).
            let first = window.first + if BY_ROW { 0 } else { s as i32 };
            let zero = first + (RPS_WORDSIZE as i32 - 1);
            let segment = (s >> SEGMENT_SHIFT) * count;
            let s_bits = (s as u32) << BUCKET_BITS;
            if cell[0] <= RPS_HITS_PER_CELL {
                for entry in &cell[1..=cell[0] as usize] {
                    let list = std::slice::from_ref(entry);
                    hits += self.add_list::<BY_ROW>(segment, list, zero, s_bits);
                }
            } else {
                // The first hit is in the cell, the others in the overflow array.
                hits += self.add_list::<BY_ROW>(segment, &cell[1..2], zero, s_bits);
                let start = cell[2] as usize / std::mem::size_of::<i32>();
                let run = &table.overflow[start..start + cell[0] as usize - 1];
                let taken = if BY_ROW {
                    0
                } else {
                    match cursors.get(s) {
                        Some(&taken) if window.known => taken as usize,
                        _ => run_start(run, zero),
                    }
                };
                let added = self.add_list::<BY_ROW>(segment, &run[taken..], zero, s_bits);
                if !BY_ROW {
                    if let Some(next) = cursors.get_mut(s) {
                        *next = (taken + added) as u32;
                    }
                }
                hits += added;
            }
            if hits >= window.most_hits {
                return s + 1;
            }
        }
        window.end
    }

    /// `s_AddToRPSBucket`: the entries of `list` up to the first one outside the buckets, whose
    /// first position has the entry `zero`, into the buckets from `segment` on; their number. With
    /// `BY_ROW` all entries inside the buckets.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:422-436
    #[inline(always)]
    fn add_list<const BY_ROW: bool>(
        &mut self,
        segment: usize,
        list: &[i32],
        zero: i32,
        s_bits: u32,
    ) -> usize {
        let Self {
            count,
            heads,
            chains,
            free,
        } = self;
        let heads = &mut heads[segment..segment + *count];
        for (made, &entry) in list.iter().enumerate() {
            let position = entry.wrapping_sub(zero) as u32;
            let bucket = (position >> BUCKET_BITS) as usize;
            let Some(head) = heads.get_mut(bucket) else {
                if BY_ROW {
                    continue;
                }
                return made;
            };
            if head.fill >= head.block.len() {
                next_block(head, &mut chains[segment + bucket], free);
            }
            head.block[head.fill] = s_bits | (position & BUCKET_MASK);
            head.fill += 1;
        }
        list.len()
    }

    /// The hits of every bucket, bucket by bucket, each bucket's in the order they were made; the
    /// buckets are empty after it.
    #[inline(always)]
    pub(crate) fn drain(&mut self, mut read: impl FnMut(RpsHits<'_>)) {
        for bucket in 0..self.count {
            for segment in 0..SEGMENTS {
                let at = segment * self.count + bucket;
                let (head, chain) = (&mut self.heads[at], &mut self.chains[at]);
                if head.fill == 0 {
                    continue;
                }
                // (One call of `read`, which is inlined here.)
                for block in 0..=chain.len() {
                    let entries = match chain.get(block) {
                        Some(full) => &full[..],
                        None => &head.block[..head.fill],
                    };
                    read(RpsHits {
                        entries,
                        bucket,
                        s_base: (segment as u32) << SEGMENT_SHIFT,
                    });
                }
                self.free.append(chain);
                head.fill = 0;
            }
        }
    }
}

/// A new block for `head`, whose block is full (kept in `chain`) or not yet taken.
#[inline(never)]
fn next_block(head: &mut Bucket, chain: &mut Vec<Block>, free: &mut Vec<Block>) {
    let fresh = free
        .pop()
        .unwrap_or_else(|| vec![0; BLOCK_ENTRIES].into_boxed_slice());
    let full = std::mem::replace(&mut head.block, fresh);
    if head.fill > 0 {
        chain.push(full);
    }
    head.fill = 0;
}

/// The first entry of the ascending `run` that is not before `zero`.
#[inline(never)]
fn run_start(run: &[i32], zero: i32) -> usize {
    // (No entry is before the first row's.)
    if zero < RPS_WORDSIZE as i32 {
        return 0;
    }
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
