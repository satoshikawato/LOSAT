//! The word finders of RPS-BLAST (`s_BlastRPSWordFinder_TwoHit`, `s_BlastRPSWordFinder_OneHit`):
//! the scan's hits on NCBI's diagonal table of the concatenation, extended on the whole
//! concatenation: a pair of hits by `x_pair::extend_pair` (LOSAT_X_RPSPAIR, default on; its walk
//! to the right is PS4a's `pssm_extend_right`), or with `LOSAT_X_RPSPAIR=0` by PS4a's
//! `pssm_extend_two_hit`, and a single hit (`-window_size 0`) by PS4a's `pssm_extend_one_hit`.
//!
//! NCBI's table has `L` entries (`diag_array_length` of the volume's `Lc`, `RpsRun::concat_length`)
//! and a hit (row `q`, query offset `s`) reads and writes the entry of its diagonal `q - s` modulo
//! `L`, and no other. NCBI reads the hits of one scan (up to 4,000,000) bucket of rows by bucket of
//! rows, each bucket's in the order of `s`.
//!
//! Here the search of a query is cut into ranges of entries (`RpsScanPlan`), which any threads
//! search in any order (`search_range`), each on a table of its range alone. Joined in the ranges'
//! order and sorted (`prelim::sort_init_hsps_by_score`), their initial HSPs are NCBI's:
//! * An extension reads the rows and the query's letters only, so an entry's initial HSPs depend on
//!   its hits and their order alone, not on another entry's.
//! * A range reads its hits as NCBI reads them, scan by scan, bucket of rows by bucket of rows, a
//!   bucket's in the order of `s` (`RpsBuckets`). Two hits of one word in one bucket have two
//!   entries, or lie in a table that has the entries of one range: that range reads the cells' hits
//!   in the order of the volume's file.
//! * Where the volume and the query have at most `L` diagonals, an entry has one diagonal, on which
//!   `q` grows with `s`: NCBI reads its hits in the order of `s` wherever its scans end. A range
//!   then ends its scans where it holds `RpsRangeSizes::pass_hits` hits, else where NCBI does
//!   (`RpsWordList::make`).
//! * The sort is stable, and two initial HSPs that it leaves in place have the same start, so they
//!   lie on one diagonal, of one range, in the order NCBI found them.
//!
//! NCBI keeps one table for the queries of a batch, moving `diag_offset` on by the query's
//! length and the window after each (`Blast_ExtendWordExit`); an entry that an earlier query
//! wrote then reads as "no hit on this diagonal yet" in both finders, as an entry never written
//! does. A worker's table here follows the same rule for the ranges it searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:331-426
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:657-703

use super::scan::{
    s_place, word_count, RpsBuckets, RpsDiagonals, RpsHits, RpsTable, RpsWordList, PLACE_BITS,
};
use super::x_pair;
use super::RpsRows;
use crate::algorithm::blastp::extension::BlastpUngappedData;
use crate::algorithm::pssm_search::rows::PssmRows;
use crate::algorithm::pssm_search::ungapped::{pssm_extend_one_hit, pssm_extend_two_hit};
use crate::seqdb::rps::{RPS_MAX_SCAN_HITS, RPS_WORDSIZE};
use crate::utils::stop::Stop;

/// The `flag` of an entry of the diagonal table (`DiagStruct`: a 31-bit signed `last_hit` and a
/// 1-bit `flag`, a bit field; here a `u32`, so that a zeroed table comes from the allocator's zeroed
/// pages (`vec![0u32; n]`, `calloc`), as NCBI's). `last_hit` is never negative here
/// (`RpsDiagTable::first_offset`), so an entry without the flag is its `last_hit`.
///
/// Its 31 bits have no sign here: a query offset plus `diag_offset` stays below 2^31 for every
/// window that is searched (`RpsUnit::check_engine_length`). From 2^30 on NCBI's signed field reads
/// back negative, and its two-hit finder drops the pair (a `-window_size` just below 2^29, in every
/// second search of a batch: rpsblast's second, fourth, ... query, with both strands rpstblastn's
/// frames +2, -1 and -3 of each query). LOSAT reports those hits (PD-LOSAT-NCBI-DEFECTS #2735).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-60
const FLAG: u32 = 1 << 31;

/// The diagonal table of one worker (`BLAST_DiagTable` of `ewp`): the entries of the range that it
/// searches.
#[derive(Default)]
pub(crate) struct RpsDiagTable {
    array: Vec<u32>,
    offset: i32,
    window: i32,
}

impl RpsDiagTable {
    /// The offset of a zeroed table: NCBI's `window`, at which an entry 0 is no hit, and a word
    /// more, so that no extension leaves an entry below 0. (A larger offset moves the entries that
    /// it writes with it; after a clear NCBI's entries are `-window`, no hit either.)
    fn first_offset(window: i32) -> i32 {
        window + RPS_WORDSIZE as i32
    }

    /// `length` entries that hold no hit, and their offset (`diag_offset`). A new table is
    /// allocated zeroed and not written (`BlastExtendWordNew`'s `calloc`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-62,145-146
    fn open(&mut self, length: usize, window: i32) -> (&mut [u32], i32) {
        if self.array.len() < length || self.window != window {
            self.array = vec![0u32; length];
            self.offset = Self::first_offset(window);
            self.window = window;
        }
        (&mut self.array[..length], self.offset)
    }

    /// `Blast_ExtendWordExit`: the offset after a search of a query of `subject_length` letters.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:167-178
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:102-104 (`s_BlastDiagClear`)
    fn exit(&mut self, subject_length: i32) {
        if self.offset >= i32::MAX / 4 {
            self.offset = Self::first_offset(self.window);
            self.array.fill(0);
        } else {
            self.offset += subject_length + self.window;
        }
    }
}

/// NCBI's length of the diagonal table of a concatenated length `concat_length` (`Lc`, also 0
/// or negative) and the word window `window` (`s_BlastDiagTableNew`): the power of 2 from 1 up that
/// is at least their sum (1 entry where the sum is 1 or less; the sum is at most 2^30,
/// `RpsUnit::check_engine_length`).
pub(crate) fn diag_array_length(concat_length: i32, window: i32) -> i32 {
    let mut length = 1i32;
    while length < concat_length + window {
        length <<= 1;
    }
    length
}

/// NCBI's `BlastInitHSP` with its `BlastUngappedData` (`BlastSaveInitHsp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RpsInitHsp {
    pub(crate) q_off: i32,
    pub(crate) s_off: i32,
    pub(crate) ungapped: BlastpUngappedData,
}

/// What the word finder of one (query, volume) reads besides its plan.
pub(crate) struct RpsWordParams<'a> {
    pub(crate) rows: RpsRows<'a>,
    /// `-window_size`; 0 is the one-hit finder.
    pub(crate) window: i32,
    /// `cutoffs->cutoff_score` of the query.
    pub(crate) cutoff: i32,
    /// `cutoffs->x_dropoff` of the query.
    pub(crate) dropoff: i32,
    /// The request to stop the search: a look before each pass over the hits, whose rest is left.
    pub(crate) stop: Stop<'a>,
}

/// The sizes of a query's ranges, which its results do not depend on (tests read others).
#[derive(Clone, Copy, Debug)]
pub(crate) struct RpsRangeSizes {
    /// The entries of a range, a power of 2 from 2,048 to `2^PLACE_BITS`.
    pub(crate) entries: usize,
    /// The hits at which a worker stops its scan and reads them, where it may: what bounds the hits
    /// that it holds (by one word's more).
    pub(crate) pass_hits: usize,
    /// The hits of one of NCBI's scans (`RPS_MAX_SCAN_HITS`).
    pub(crate) scan_hits: usize,
    /// The most words of a query whose list a worker keeps for the next range (`RpsWordList`).
    pub(crate) kept_words: usize,
    /// The words that it lists at a time where it does not keep the list.
    pub(crate) section_words: usize,
}

impl RpsRangeSizes {
    /// 65,536 entries: a CDD volume has 5 to 15 ranges for a protein. A worker holds a range's table
    /// (256 KB), its hits (2 MB, but up to `scan_hits` of them, 16 MB, where diagonals share
    /// entries; the buckets' blocks add 4 KB for each bucket and segment of 65,536 letters that has
    /// a hit) and a list of words (2 MB, more where many words have few hits).
    pub(crate) const SEARCH: Self = Self {
        entries: 1 << PLACE_BITS,
        pass_hits: 1 << 19,
        scan_hits: RPS_MAX_SCAN_HITS as usize,
        kept_words: 1 << 17,
        section_words: 1 << 12,
    };

    /// The ranges of a table of `entries` entries (one for none).
    fn ranges(&self, entries: usize) -> usize {
        entries.div_ceil(self.entries).max(1)
    }
}

/// A volume as the plans of its queries read it: its concatenated rows and NCBI's `L`.
#[derive(Clone, Copy)]
pub(crate) struct RpsScanShape {
    rows: usize,
    length: usize,
    sizes: RpsRangeSizes,
}

impl RpsScanShape {
    /// The shape of a volume of `rows` concatenated rows searched with the concatenated length
    /// `concat_length` (`Lc`) and `-window_size` `window`.
    pub(crate) fn new(rows: usize, concat_length: i32, window: i32, sizes: RpsRangeSizes) -> Self {
        Self {
            rows,
            length: diag_array_length(concat_length, window) as usize,
            sizes,
        }
    }

    /// The diagonals of a query of `letters` letters: from its last word on the first row to its
    /// first word on the last row.
    fn diagonals(&self, letters: usize) -> usize {
        match word_count(letters) {
            0 => 0,
            words => self.rows + words - 1,
        }
    }

    /// The most ranges that the plan of a query of `letters` letters has.
    pub(crate) fn most_ranges(&self, letters: usize) -> usize {
        self.sizes.ranges(self.diagonals(letters).min(self.length))
    }
}

/// How a query (or a chunk of a long one) is searched on a volume: in `ranges` parts, each by one
/// call of `search_range`.
pub(crate) struct RpsScanPlan<'a> {
    table: RpsTable<'a>,
    shape: RpsScanShape,
    /// Whether an entry of the table can have several diagonals of the query.
    shared: bool,
    pub(crate) ranges: usize,
}

impl<'a> RpsScanPlan<'a> {
    /// The plan of `subject` on a volume of `shape`, whose table is `table` with ascending lists
    /// and `file_table` as its file has it, which a query of one range reads.
    pub(crate) fn new(
        shape: RpsScanShape,
        table: RpsTable<'a>,
        file_table: RpsTable<'a>,
        subject: &[u8],
    ) -> Self {
        let ranges = shape.most_ranges(subject.len());
        Self {
            table: if ranges == 1 { file_table } else { table },
            shape,
            shared: shape.diagonals(subject.len()) > shape.length,
            ranges,
        }
    }
}

/// The scratch of one worker's word finder: its diagonal table, its buckets and the hits left of
/// the words of the query that it searches.
#[derive(Default)]
pub(crate) struct RpsWordScratch {
    diag: RpsDiagTable,
    buckets: RpsBuckets,
    list: RpsWordList,
}

impl RpsWordScratch {
    /// The start of a volume's search, whose queries are other plans than the last volume's.
    pub(crate) fn start_volume(&mut self) {
        self.list.at = None;
    }
}

/// The part of `BlastRPSWordFinder` on `subject` (the query's letters) that the range `range` of
/// `plan` has: its initial HSPs into `init_hsps`. `query` tells the plans of a run apart.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:265-283
///
/// The extensions read the rows as `RpsRowsWhole` where `Lc` is the rows' count (every search but
/// one over an alias file whose `LENGTH` and `NSEQ` give another `Lc`), else as `RpsRows` with `Lc`
/// and NCBI's step past the rows, out of line: the common instantiation carries neither the bound
/// nor the step (fix rounds 6 and 8 of line RG D1a-4).
///
/// LOSAT_X_RPSPAIR (`x_pair`, default on) picks the extension of a pair of hits once here; `=0`
/// runs `pssm_extend_two_hit`.
pub(crate) fn search_range(
    params: &RpsWordParams<'_>,
    plan: &RpsScanPlan<'_>,
    (query, range): (usize, usize),
    scratch: &mut RpsWordScratch,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    search_range_with(
        params,
        plan,
        (query, range),
        scratch,
        subject,
        init_hsps,
        x_pair::on(),
    );
}

/// `search_range` with a pair of hits extended by `x_pair::extend_pair` (`pair`) or by
/// `pssm_extend_two_hit`.
#[inline(always)]
fn search_range_with(
    params: &RpsWordParams<'_>,
    plan: &RpsScanPlan<'_>,
    at: (usize, usize),
    scratch: &mut RpsWordScratch,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
    pair: bool,
) {
    if word_count(subject.len()) == 0 {
        return;
    }
    let search = match (params.rows.whole().is_some(), params.window > 0, pair) {
        (true, true, true) => search_whole::<true, true>,
        (true, true, false) => search_whole::<true, false>,
        (true, false, _) => search_whole::<false, false>,
        (false, true, true) => search_other::<true, true>,
        (false, true, false) => search_other::<true, false>,
        (false, false, _) => search_other::<false, false>,
    };
    search(params, plan, at, scratch, subject, init_hsps);
}

#[inline(never)]
fn search_whole<const TWO_HIT: bool, const PAIR: bool>(
    params: &RpsWordParams<'_>,
    plan: &RpsScanPlan<'_>,
    at: (usize, usize),
    scratch: &mut RpsWordScratch,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    let rows = params.rows.whole().expect("asked by the caller");
    search_entries::<_, TWO_HIT, PAIR>(params, &rows, plan, at, scratch, subject, init_hsps);
}

#[cold]
#[inline(never)]
fn search_other<const TWO_HIT: bool, const PAIR: bool>(
    params: &RpsWordParams<'_>,
    plan: &RpsScanPlan<'_>,
    at: (usize, usize),
    scratch: &mut RpsWordScratch,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    let rows = &params.rows;
    search_entries::<_, TWO_HIT, PAIR>(params, rows, plan, at, scratch, subject, init_hsps);
}

/// One range of a query's table entries (module doc).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:331-426
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:657-703
#[inline(always)]
fn search_entries<R: PssmRows, const TWO_HIT: bool, const PAIR: bool>(
    params: &RpsWordParams<'_>,
    rows: &R,
    plan: &RpsScanPlan<'_>,
    (query, range): (usize, usize),
    scratch: &mut RpsWordScratch,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    let RpsScanShape {
        rows: num_rows,
        length,
        sizes,
    } = plan.shape;
    let words = word_count(subject.len());
    let RpsWordScratch {
        diag,
        buckets,
        list,
    } = scratch;
    let (table, diag_offset) = diag.open(sizes.entries.min(length), params.window);
    // The range's first diagonal. The others of its entries lie `length` apart, but where one range
    // has all entries, and so all hits.
    let width = sizes.entries as i32;
    let first = range as i32 * width - (words as i32 - 1);
    let (last, end_row, most_hits) = if plan.shared {
        (u32::MAX, num_rows, usize::MAX)
    } else {
        let end_row = num_rows.min((range + 1) * sizes.entries);
        (width as u32 - 1, end_row, sizes.pass_hits)
    };
    let diagonals = RpsDiagonals {
        first,
        width,
        every: (plan.shared && plan.ranges > 1).then_some(length as i32),
    };
    let first_row = if plan.shared {
        0
    } else {
        first.max(0) as usize
    };
    buckets.open(first_row..end_row);
    // A worker that goes on with the next range of a query has the list of its words.
    let known = list.at == Some((query, range));
    let kept = !plan.shared && plan.ranges > 1 && words <= sizes.kept_words;
    let section_words = if kept { words } else { sizes.section_words };
    list.at = kept.then_some((query, range + 1));
    // The hits left of NCBI's scan; a scan without `shared` may end anywhere.
    let scan_hits = if plan.shared {
        sizes.scan_hits
    } else {
        usize::MAX
    };
    let mut room = scan_hits;
    let mut from = 0;
    'words: while from < words {
        let to = words.min(from + section_words);
        from = if known {
            to
        } else {
            let section = from..to;
            list.make(
                &plan.table,
                subject,
                section,
                num_rows,
                diagonals,
                &mut room,
            )
        };
        let scan_ends = from < to || from == words;
        if from < to {
            room = scan_hits;
        }
        let mut read = 0;
        loop {
            // (A pass reads at most one word's hits above `most_hits`, or one of NCBI's scans.)
            if params.stop.asked() {
                leave(buckets, list);
                break 'words;
            }
            #[cfg(test)]
            params.stop.note("rps scan");
            read = buckets.fill(plan.table.overflow, list, read, (first, last), most_hits);
            let listed = read == list.len();
            if buckets.hits >= most_hits || (listed && scan_ends) {
                buckets.drain(|hits| {
                    read_block::<R, TWO_HIT, PAIR>(
                        params,
                        rows,
                        subject,
                        table,
                        diag_offset,
                        first,
                        hits,
                        init_hsps,
                    );
                });
            }
            if listed {
                break;
            }
        }
    }
    diag.exit(subject.len() as i32);
}

/// A scan that the search's caller stopped: no hit and no list stays for the scratch's next range.
#[cold]
#[inline(never)]
fn leave(buckets: &mut RpsBuckets, list: &mut RpsWordList) {
    buckets.drain(|_| {});
    list.at = None;
}

/// The body of both word finders' loops on the hits of one block. `table` has the entries of the
/// range, a power of 2 of them, its first one that of the diagonal `first`. (A function of its own:
/// the loop keeps its values in registers.)
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:331-426
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:657-703
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn read_block<R: PssmRows, const TWO_HIT: bool, const PAIR: bool>(
    params: &RpsWordParams<'_>,
    rows: &R,
    subject: &[u8],
    table: &mut [u32],
    diag_offset: i32,
    first: i32,
    hits: RpsHits<'_>,
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    let wordsize = RPS_WORDSIZE as i32;
    let window = params.window;
    // Slice to `mask + 1` so that a masked place is statically in bounds.
    let mask = table.len() as u32 - 1;
    let table = &mut table[..=mask as usize];
    // The entry of a hit at the segment's first offset.
    let s_diag_offset = diag_offset as u32 + hits.s_base;
    // LOSAT_X_RPSPAIR: the extensions of `PAIR`, for the `xstats` line at exit (added once a
    // block; without the feature the count is not kept).
    let mut pairs = 0u64;
    for &hit in hits.entries {
        let entry = &mut table[(hit & mask) as usize];
        // `subject_offset + diag_offset`.
        let now = s_place(hit) + s_diag_offset;
        let last = *entry;
        let first_end = if TWO_HIT {
            if last & FLAG != 0 {
                if now >= last & !FLAG {
                    *entry = now;
                }
                continue;
            }
            let diff = now.wrapping_sub(last) as i32;
            if diff >= window {
                *entry = now;
                continue;
            }
            if diff < wordsize {
                continue;
            }
            last as i32 - diag_offset + wordsize
        } else {
            if now < last {
                continue;
            }
            0
        };
        let subject_offset = hits.s_base + s_place(hit);
        let query_offset = hits.query_offset(hit, subject_offset, first) as i32;
        let subject_offset = subject_offset as i32;
        let (ungapped, last_off, extended) = if !TWO_HIT {
            let hit = pssm_extend_one_hit(
                rows,
                subject,
                subject_offset,
                query_offset,
                params.dropoff,
                wordsize,
            );
            (hit.ungapped_data, hit.s_last_off, true)
        } else {
            let hit = if PAIR {
                pairs += 1;
                x_pair::extend_pair(
                    rows,
                    subject,
                    first_end,
                    subject_offset,
                    query_offset,
                    params.dropoff,
                )
            } else {
                pssm_extend_two_hit(
                    rows,
                    subject,
                    first_end,
                    subject_offset,
                    query_offset,
                    params.dropoff,
                    wordsize,
                )
            };
            (hit.ungapped_data, hit.s_last_off, hit.right_extend)
        };
        if ungapped.score >= params.cutoff {
            init_hsps.push(RpsInitHsp {
                q_off: query_offset,
                s_off: subject_offset,
                ungapped,
            });
        }
        *entry = if extended {
            // (The one-hit finder has no flag.)
            (last_off - (wordsize - 1) + diag_offset) as u32 | if TWO_HIT { FLAG } else { 0 }
        } else {
            now
        };
    }
    if PAIR {
        x_pair::count(pairs);
    }
}

#[cfg(test)]
#[path = "wordfinder_tests.rs"]
mod tests;
