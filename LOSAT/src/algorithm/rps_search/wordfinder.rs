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
//! * An entry's hits are on diagonals that lie a multiple of `L` apart. On one diagonal `q` grows
//!   with `s`, so NCBI reads its hits in the order of `s`, whatever the buckets and scans.
//! * Where the volume and the query have at most `L` diagonals, an entry has one diagonal: its
//!   hits may be made in any windows of buckets and stopped at any word.
//! * Else, of two hits of one entry in one scan whose words span at most `L - 2,048`, the one on
//!   the lower diagonal has its row more than a bucket before the other's, and NCBI reads it first:
//!   a range reads, scan by scan, the hits of its diagonals `d`, then those of `d + L`, and so on.
//!   Where a scan spans more, the query is one range, read in NCBI's order (`search_by_rows`).
//! * An extension reads the rows and the query's letters only, so an entry's initial HSPs depend on
//!   its hits alone.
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
    ncbi_scans, place, s_place, word_count, RpsBuckets, RpsCursors, RpsHits, RpsTable, RpsWindow,
};
use super::x_pair;
use super::RpsRows;
use crate::algorithm::blastp::extension::BlastpUngappedData;
use crate::algorithm::pssm_search::rows::PssmRows;
use crate::algorithm::pssm_search::ungapped::{pssm_extend_one_hit, pssm_extend_two_hit};
use crate::seqdb::rps::{RPS_BUCKET_BITS, RPS_BUCKET_SIZE, RPS_MAX_SCAN_HITS, RPS_WORDSIZE};

/// One entry of the diagonal table (`DiagStruct`: a 31-bit signed `last_hit` and a 1-bit
/// `flag`), packed in a `u32` as NCBI's bit fields are. The table is a `Vec<u32>` so that a
/// zeroed one comes from the allocator's zeroed pages (`vec![0u32; n]`, `calloc`), as NCBI's.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:57-60
trait RpsDiag {
    fn last_hit(&self) -> i32;
    fn flag(&self) -> bool;
    fn set(&mut self, last_hit: i32, flag: bool);
}

impl RpsDiag for u32 {
    #[inline(always)]
    fn last_hit(&self) -> i32 {
        ((*self << 1) as i32) >> 1
    }

    #[inline(always)]
    fn flag(&self) -> bool {
        *self >> 31 != 0
    }

    #[inline(always)]
    fn set(&mut self, last_hit: i32, flag: bool) {
        *self = (last_hit as u32 & 0x7fff_ffff) | (u32::from(flag) << 31);
    }
}

/// The diagonal table of one worker (`BLAST_DiagTable` of `ewp`): the entries of the range that it
/// searches, or NCBI's whole table for a query read in NCBI's order.
#[derive(Default)]
pub(crate) struct RpsDiagTable {
    array: Vec<u32>,
    offset: i32,
    window: i32,
}

impl RpsDiagTable {
    /// `length` entries that hold no hit, and their offset (`diag_offset`). A new table is
    /// allocated zeroed and not written (`BlastExtendWordNew`'s `calloc`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-62,145-146
    fn open(&mut self, length: usize, window: i32) -> (&mut [u32], i32) {
        if self.array.len() < length || self.window != window {
            self.array = vec![0u32; length];
            self.offset = window;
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
            self.offset = self.window;
            for entry in &mut self.array {
                entry.set(-self.window, false);
            }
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
}

/// The sizes of a query's ranges, which its results do not depend on (tests read others).
#[derive(Clone, Copy, Debug)]
pub(crate) struct RpsRangeSizes {
    /// The buckets of 2,048 table entries of a range.
    pub(crate) buckets: usize,
    /// The hits at which a pass over the query's words stops, to be read before the next: what
    /// bounds the hits that a worker holds (by one word's more).
    pub(crate) pass_hits: usize,
    /// The hits of one of NCBI's scans (`RPS_MAX_SCAN_HITS`).
    pub(crate) scan_hits: i32,
    /// The buckets of 2,048 rows whose hits a query read in NCBI's order holds at a time.
    pub(crate) row_buckets: usize,
}

impl RpsRangeSizes {
    /// 32,768 entries: a CDD volume has 10 to 30 ranges for a protein, and the range's table and
    /// buckets (128 KB and at least 64 KB) stay in a core's cache. 262,144 hits: 1 MB.
    pub(crate) const SEARCH: Self = Self {
        buckets: 16,
        pass_hits: 1 << 18,
        scan_hits: RPS_MAX_SCAN_HITS,
        row_buckets: 64,
    };

    /// The ranges of a table of `entries` entries (one for none).
    fn ranges(&self, entries: usize) -> usize {
        entries.div_ceil(self.buckets * RPS_BUCKET_SIZE).max(1)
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
    /// The entries of the table that the query's diagonals use, from its first diagonal's on.
    entries: usize,
    /// The word after the last one of each scan: NCBI's scans where diagonals share entries, else
    /// one of all words.
    scans: Vec<usize>,
    /// Whether the query is one range that is read in NCBI's order.
    by_rows: bool,
    pub(crate) ranges: usize,
}

impl<'a> RpsScanPlan<'a> {
    /// The plan of `subject` on a volume of `shape`, whose table is `table` with ascending lists
    /// and `file_table` as its file has it, which NCBI's order reads.
    pub(crate) fn new(
        shape: RpsScanShape,
        table: RpsTable<'a>,
        file_table: RpsTable<'a>,
        subject: &[u8],
    ) -> Self {
        let diagonals = shape.diagonals(subject.len());
        let mut plan = Self {
            table,
            shape,
            entries: diagonals.min(shape.length),
            scans: vec![word_count(subject.len())],
            by_rows: false,
            ranges: shape.most_ranges(subject.len()),
        };
        if diagonals > shape.length {
            plan.scans = ncbi_scans(&table, subject, shape.sizes.scan_hits);
            let mut from = 0;
            let longest = plan
                .scans
                .iter()
                .map(|&end| end - std::mem::replace(&mut from, end))
                .max();
            if longest.unwrap_or(0) + RPS_BUCKET_SIZE > shape.length {
                plan.table = file_table;
                plan.by_rows = true;
                plan.ranges = 1;
            }
        }
        plan
    }
}

/// The scratch of one worker's word finder: its diagonal table, its buckets and where the words of
/// the query that it searches stand in their lists.
#[derive(Default)]
pub(crate) struct RpsWordScratch {
    diag: RpsDiagTable,
    buckets: RpsBuckets,
    cursors: RpsCursors,
}

impl RpsWordScratch {
    /// The start of a volume's search, whose queries are other plans than the last volume's.
    pub(crate) fn start_volume(&mut self) {
        self.cursors.at = None;
    }
}

/// The part of `BlastRPSWordFinder` on `subject` (the query's letters) that the range `range` of
/// `plan` has: its initial HSPs into `init_hsps`. `query` tells the plans of a run apart.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:265-283
///
/// The extensions read the rows as `RpsRowsWhole` where `Lc` is the rows' count (every search but
/// one over an alias file whose `LENGTH` and `NSEQ` give another `Lc`, or one in NCBI's order), else
/// as `RpsRows` with `Lc` and NCBI's step past the rows, out of line: the common instantiation
/// carries neither the bound nor the step (fix rounds 6 and 8 of line RG D1a-4).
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
    if plan.entries == 0 {
        return;
    }
    let whole = params.rows.whole().is_some() && !plan.by_rows;
    let search = match (whole, params.window > 0, pair) {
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
    search_diagonals::<_, TWO_HIT, PAIR>(params, &rows, plan, at, scratch, subject, init_hsps);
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
    if plan.by_rows {
        search_by_rows::<_, TWO_HIT, PAIR>(params, rows, plan, subject, init_hsps);
    } else {
        search_diagonals::<_, TWO_HIT, PAIR>(params, rows, plan, at, scratch, subject, init_hsps);
    }
}

/// One range of a query's table entries (module doc).
#[inline(always)]
fn search_diagonals<R: PssmRows, const TWO_HIT: bool, const PAIR: bool>(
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
    let first_entry = range * sizes.buckets * RPS_BUCKET_SIZE;
    // (The last range of a table whose entries are shared ends at a bucket's end: `L` is then a
    // multiple of 2,048.)
    let count = (plan.entries - first_entry)
        .div_ceil(RPS_BUCKET_SIZE)
        .min(sizes.buckets);
    let RpsWordScratch {
        diag,
        buckets,
        cursors,
    } = scratch;
    let (table, diag_offset) = diag.open(count * RPS_BUCKET_SIZE, params.window);
    buckets.open(count);
    cursors.prepare(words);
    // A worker that goes on with the next range of a query finds its words' lists where the range
    // before ended, unless that range read them for several diagonals of an entry.
    let known = cursors.at == Some((query, range));
    let shared = plan.entries == length;
    cursors.at = (!shared).then_some((query, range + 1));
    let mut from = 0;
    for &end in &plan.scans {
        let mut first = first_entry as i64 - (words as i64 - 1);
        while first < num_rows as i64 {
            let mut next = from;
            while next < end {
                let window = RpsWindow {
                    from: next,
                    end,
                    first: first as i32,
                    most_hits: sizes.pass_hits,
                    known,
                };
                next = buckets.fill::<false>(&plan.table, subject, &window, cursors);
                buckets.drain(|hits| {
                    let start = hits.bucket << RPS_BUCKET_BITS;
                    let entries = &mut table[start..start + RPS_BUCKET_SIZE];
                    read_block::<R, TWO_HIT, PAIR, false>(
                        params,
                        rows,
                        subject,
                        entries,
                        RPS_BUCKET_SIZE as i32 - 1,
                        diag_offset,
                        first as i32 + start as i32,
                        hits,
                        init_hsps,
                    );
                });
            }
            first += length as i64;
        }
        from = end;
    }
    diag.exit(subject.len() as i32);
}

/// A whole query in NCBI's order, on NCBI's table: scan by scan, bucket of rows by bucket of rows.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:331-426
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:657-703
#[cold]
#[inline(never)]
fn search_by_rows<R: PssmRows, const TWO_HIT: bool, const PAIR: bool>(
    params: &RpsWordParams<'_>,
    rows: &R,
    plan: &RpsScanPlan<'_>,
    subject: &[u8],
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    // The table and the buckets are of the whole volume: not kept.
    let (mut diag, mut buckets) = (RpsDiagTable::default(), RpsBuckets::default());
    let length = plan.shape.length;
    let (table, diag_offset) = diag.open(length, params.window);
    let row_buckets = plan.shape.sizes.row_buckets;
    buckets.open(row_buckets.min(plan.shape.rows / RPS_BUCKET_SIZE + 1));
    let mut from = 0;
    for &end in &plan.scans {
        for first in (0..plan.shape.rows).step_by(row_buckets * RPS_BUCKET_SIZE) {
            let window = RpsWindow {
                from,
                end,
                first: first as i32,
                most_hits: usize::MAX,
                known: false,
            };
            buckets.fill::<true>(&plan.table, subject, &window, &mut RpsCursors::default());
            buckets.drain(|hits| {
                let first = first + (hits.bucket << RPS_BUCKET_BITS);
                read_block::<R, TWO_HIT, PAIR, true>(
                    params,
                    rows,
                    subject,
                    table,
                    length as i32 - 1,
                    diag_offset,
                    first as i32,
                    hits,
                    init_hsps,
                );
            });
        }
        from = end;
    }
}

/// The body of both word finders' loops on the hits of one block. `table` has `mask + 1` entries:
/// the bucket's own, whose place is the hit's (`first` is their first diagonal), or with `BY_ROW`
/// NCBI's whole table (`first` is the bucket's first row).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:331-426
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:657-703
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn read_block<R: PssmRows, const TWO_HIT: bool, const PAIR: bool, const BY_ROW: bool>(
    params: &RpsWordParams<'_>,
    rows: &R,
    subject: &[u8],
    table: &mut [u32],
    mask: i32,
    diag_offset: i32,
    first: i32,
    hits: RpsHits<'_>,
    init_hsps: &mut Vec<RpsInitHsp>,
) {
    let wordsize = RPS_WORDSIZE as i32;
    let window = params.window;
    // Slice to `mask + 1` so that a masked place is statically in bounds.
    let table = &mut table[..=mask as usize];
    let entries = hits.entries;
    let s_base = hits.s_base as i32;
    // `subject_offset + diag_offset` is `s + s_diag_offset`.
    let s_diag_offset = diag_offset.wrapping_add(s_base);
    // LOSAT_X_RPSPAIR: the extensions of `PAIR`, for the `xstats` line at exit (added once a
    // block; without the feature the count is not kept).
    let mut pairs = 0u64;
    // An index loop (the slice iterator's step took six instructions per hit here).
    let mut next = 0;
    while next < entries.len() {
        let hit = entries[next];
        next += 1;
        let at = place(hit) as i32;
        let s = s_place(hit) as i32;
        let diagonal = if BY_ROW {
            (first + at).wrapping_sub(s_base + s)
        } else {
            at
        };
        let entry = &mut table[(diagonal & mask) as usize];
        let query_offset = if BY_ROW {
            first + at
        } else {
            first + at + s_base + s
        };
        let subject_offset = s_base + s;
        if !TWO_HIT {
            if s < entry.last_hit() - s_diag_offset {
                continue;
            }
            let hit = pssm_extend_one_hit(
                rows,
                subject,
                subject_offset,
                query_offset,
                params.dropoff,
                wordsize,
            );
            if hit.ungapped_data.score >= params.cutoff {
                init_hsps.push(RpsInitHsp {
                    q_off: query_offset,
                    s_off: subject_offset,
                    ungapped: hit.ungapped_data,
                });
            }
            entry.set(hit.s_last_off - (wordsize - 1) + diag_offset, entry.flag());
            continue;
        }
        if entry.flag() {
            if s + s_diag_offset < entry.last_hit() {
                continue;
            }
            entry.set(s + s_diag_offset, false);
        } else {
            // `last_hit - diag_offset` less the segment's first offset.
            let last_hit = entry.last_hit() - s_diag_offset;
            let diff = s - last_hit;
            if diff >= window {
                entry.set(s + s_diag_offset, entry.flag());
                continue;
            }
            if diff < wordsize {
                continue;
            }
            let first_end = s_base + last_hit + wordsize;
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
            if hit.ungapped_data.score >= params.cutoff {
                init_hsps.push(RpsInitHsp {
                    q_off: query_offset,
                    s_off: subject_offset,
                    ungapped: hit.ungapped_data,
                });
            }
            if hit.right_extend {
                entry.set(hit.s_last_off - (wordsize - 1) + diag_offset, true);
            } else {
                entry.set(s + s_diag_offset, entry.flag());
            }
        }
    }
    if PAIR {
        x_pair::count(pairs);
    }
}

#[cfg(test)]
#[path = "wordfinder_tests.rs"]
mod tests;
