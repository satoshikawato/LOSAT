//! NCBI's Smith-Waterman kernels of the composition-based redo (`-use_sw_tback`): the score and
//! right-hand ends of the locally optimal alignment (`Blast_SmithWatermanScoreOnly`), its
//! left-hand ends (`Blast_SmithWatermanFindStart`) and the ranges that later alignments of the
//! same window must not use (`Blast_ForbiddenRanges`), ported line by line (series PR, item
//! PS11c-3; DECISIONS 26 D7 of line PS).
//!
//! The kernels read the score rows through the caller's row source: a closure that gives the row
//! of a query position. NCBI's `positionSpecific` reads `matrix[queryPos]` (a PSSM: RPS-BLAST's
//! profiles now) and otherwise `matrix[query[queryPos]]` (a square matrix: blastp's and psiblast's
//! redo later); both are row sources of one kernel.
//!
//! NCBI's version without forbidden ranges (`BLbasicSmithWatermanScoreOnly`,
//! `BLSmithWatermanFindStart`) and the version with them (`BLspecialSmithWatermanScoreOnly`,
//! `BLspecialSmithWatermanFindStart`) differ only in the forbidden test of each cell, and a
//! position without forbidden ranges passes that test, so one scan of each kind serves both.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:544-575

use crate::core::blast_util::BLASTAA_SIZE;
use crate::utils::glibc_fma_libm::GlibcLibm;

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:38-43
/// `SwGapInfo`: one column of the row that the scans keep.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct SwGapInfo {
    no_gap: i32,
    gap_exists: i32,
}

/// The memory of the scans (`scoreVector`, which NCBI allocates for each call).
#[derive(Debug, Default)]
pub(crate) struct SwScratch {
    score_vector: Vec<SwGapInfo>,
    /// The subject's letters as the scans read them (`row_column`, `ScanRow`); while a row with
    /// forbidden ranges is scanned, `FORBIDDEN_LETTER` at the positions they hold
    /// (`forbid_cells`).
    letters: Vec<u8>,
    /// The recording scan's record of the live window (`recorded_scan`), its memory kept from one
    /// window to the next (`ScanRecord::finish`).
    record: ScanRecord,
}

/// The best cell of one tile of the recording scan (`recorded_scan`, `ScanRecord`): its score,
/// query position and subject position, the first cell, in row order and then subject order, with
/// the tile's largest score; score 0 (positions 0) when no cell of the tile is above 0. The
/// positions are `i32`, as NCBI's are `Int4` (`bestQueryPos`, `bestMatchSeqPos`): 12 bytes of
/// the record a tile (`ScanRecord::bests`, or three of its words past the first form's segments;
/// `ScanRecord::resize_tiles` checks that the window's positions fit).
///
/// A tile is a rectangle of the window, so its rows in order, each from the best of the rows
/// before it in the tile (strict `>`, from 0), give the first of its cells with its largest score
/// in the window's own order (rows, then subject positions). NCBI's result, the first cell of the
/// whole scan above 0 and above every cell before it (strict `>`), is the cell with the largest
/// score and, among those, the smallest query position and then subject position: the tile bests
/// give it (`TileBest::before`), in whatever order the tiles were computed.
// No NCBI counterpart: NCBI keeps only the best cell of the whole scan (smith_waterman.c:326-330);
// the tile bests combined give that cell (`recorded_scan`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct TileBest {
    score: i32,
    query_pos: i32,
    match_seq_pos: i32,
}

impl TileBest {
    #[inline(always)]
    fn triple(self) -> Triple {
        [self.score, self.query_pos, self.match_seq_pos].map(|value| value as u32)
    }

    #[inline(always)]
    fn of_triple(triple: Triple) -> Self {
        let [score, query_pos, match_seq_pos] = triple.map(|word| word as i32);
        Self {
            score,
            query_pos,
            match_seq_pos,
        }
    }

    /// Whether NCBI's scan ends at `self` rather than at `other` of an other tile: a larger score,
    /// or the same score above 0 at an earlier cell (rows, then subject positions).
    #[inline(always)]
    fn before(self, other: Self) -> bool {
        self.score > other.score
            || (self.score == other.score
                && self.score > 0
                && (self.query_pos, self.match_seq_pos) < (other.query_pos, other.match_seq_pos))
    }
}

/// A `CutCarry` or a `TileBest` in the record's words (`ScanRecord::words`): its three `i32`, each
/// as its 32 bits (`as u32` and back `as i32` give every value back).
type Triple = [u32; 3];

/// The checkpoints of a window besides those that `CHECKPOINT_VALUES` adds (`row_segments`).
const CHECKPOINTS: usize = 6;

/// The column values that `row_segments` shares out over a window's columns as further
/// checkpoints (`ceil(16384 / columns)` more); the width of the strips whose number a window's
/// strips do not pass, and the widest strip of a query of at most 1,365 positions (`tile_shape`).
const CHECKPOINT_VALUES: usize = 16_384;

/// The segments of rows of the record of checkpoints alone (the record's first form, every column
/// in one strip) in a window of `columns` subject positions: `7 + ceil(16384 / columns)`, so that
/// a narrow window (blastx's) keeps more checkpoints than a wide one (blastp's whole proteins) and
/// a scan from the checkpoint before a changed row computes few rows (`tile_shape`).
// No NCBI counterpart: the spacing of the record's checkpoints.
fn row_segments(columns: usize) -> usize {
    CHECKPOINTS + 1 + CHECKPOINT_VALUES.div_ceil(columns.max(1))
}

/// The rows `u` of a segment of the record's first form (checkpoints alone, every column in one
/// strip) in a window of `rows` query positions and `columns` subject positions:
/// `ceil(rows / row_segments(columns))`, at least 1.
// No NCBI counterpart: the spacing of the record's checkpoints.
fn unit_rows(rows: usize, columns: usize) -> usize {
    rows.div_ceil(row_segments(columns)).max(1)
}

/// The bytes of the record's words and tile bests (`ScanRecord::words`, `ScanRecord::bests`) of a
/// window of `rows` query positions and `columns` subject positions in tiles of `step` rows by
/// `strip` subject positions (both at least 1): its checkpoints' coded columns, its cuts, for
/// each strip past the first a word for its top edge (`TopEdge`) and a word for the score of its
/// first column at each checkpoint (`ScanRecord::store`), and its tile bests, in `u64` so that no
/// product overflows a 32-bit `usize`.
// No NCBI counterpart: the size of the record.
fn record_bytes(rows: usize, columns: usize, step: usize, strip: usize) -> u64 {
    let size = |bytes: usize| bytes as u64;
    let (segments, strips) = (size(rows.div_ceil(step)), size(columns.div_ceil(strip)));
    let checkpoints = segments.saturating_sub(1);
    checkpoints * size(columns) * size(size_of::<CodedColumn>())
        + strips.saturating_sub(1)
            * (size(rows) * size(size_of::<CutCarry>())
                + (1 + checkpoints) * size(size_of::<u32>()))
        + segments * strips * size(size_of::<TileBest>())
}

/// The tiles of the record (`ScanRecord`) of a window of `rows` query positions and `columns`
/// subject positions: `(step, strip)`, the rows of a segment and the subject positions of a strip.
/// Of the record's first form (checkpoints alone, every column one strip, segments of
/// `u = ceil(rows / row_segments(columns))` rows, at least 1; `k = 1`) and the tilings of `k`
/// strips for each `k` from `ceil(columns / max(16384, 12 * rows))` to `ceil(columns / 16384)`,
/// the one whose words take the fewest bytes (`record_bytes`; the fewest strips among equals). A
/// tiling of `k` strips of `ceil(columns / k)` positions (`k'` strips, `k' <= k`, the last one
/// narrower by the rounding) takes segments of `min(rows, u * k')` rows:
///
/// - its tiles are at least as many as the first form's segments, each at most `u * k'` rows by
///   `ceil(columns / k')` positions: the cells of a segment of the first form and fewer than
///   `u * k'` more, so that a later scan computes tiles about as large as the first form's
///   segments;
/// - its strips are at most `max(16384, 12 * rows)` positions wide where `k >= 2`, so that the cuts
///   (12 bytes a row) keep at most 1 byte a column and a wide window's strips are computed one by
///   one, and at most as many as strips of 16,384 positions would make: a window of at most 16,384
///   columns is one strip of segments of `u` rows, the first form itself;
/// - the first form is always one of them, so the words and tile bests never take more bytes than
///   the first form's, in any window. In a window of 2 rows or more and more than
///   `max(16384, 12 * rows)` columns, the tiling of the fewest strips (`k' >= 2`) keeps at most
///   half the first form's checkpoints and one fewer at least (`4 * columns` bytes each) for cuts
///   of fewer than `columns` bytes, a word a cut and one a cut at each of its checkpoints and
///   fewer than `k'` more tile bests, so that tiling or one of fewer bytes is taken there; a
///   window of 1 row (or none) keeps no checkpoint to give up and takes the first form.
///
/// As the tiles are at least as many as the first form's segments (`k' * ceil(rows / (u * k'))`
/// tiles, below `rows / u + k'`), the window's words and tile bests take at most the bytes of the
/// first form's coded columns and segment bests, so its words with its tile bests past the first
/// form's segments, three words each (`ScanRecord::words`), take at most the first form's coded
/// columns, and its other tile bests are as many as the first form's segment bests
/// (`ScanRecord::bests`). The record's other memory that grows with the window, a list header for
/// each strip of each checkpoint (`ScanRecord::escapes`), is at most the first form's: `k'` strips
/// by `ceil(ceil(rows / u) / k') - 1` checkpoints, fewer than `ceil(rows / u)` lists in all, so at
/// most the first form's `ceil(rows / u) - 1`. The record reserves the first form's checkpoints
/// for its words and lists before they grow (`ScanRecord::resize_tiles`), so a thread's words,
/// lists and tile bests take exactly the first form's capacities, through the same allocations,
/// and are never longer.
///
/// At most two tilings where `12 * rows <= 16384` (`k = 1` and `ceil(columns / 16384)`) and at
/// most `ceil(columns / 16384)` in any window, sized once a window (`ScanRecord::resize`). Every
/// tiling gives the values of the scan of every row (`recorded_scan`).
// No NCBI counterpart: the spacing of the record's checkpoints and cuts.
fn tile_shape(rows: usize, columns: usize) -> (usize, usize) {
    let unit = unit_rows(rows, columns);
    let widest = CHECKPOINT_VALUES.max(rows.saturating_mul(size_of::<CutCarry>()));
    let fewest = columns.div_ceil(widest).max(2);
    let most = columns.div_ceil(CHECKPOINT_VALUES);
    let mut best = (u64::MAX, 1, 1);
    for k in std::iter::once(1).chain(fewest..=most) {
        let strip = columns.div_ceil(k).max(1);
        let strips = columns.div_ceil(strip).max(1);
        let step = rows.min(unit.saturating_mul(strips)).max(1);
        let bytes = record_bytes(rows, columns, step, strip);
        if bytes < best.0 {
            best = (bytes, step, strip);
        }
    }
    (best.1, best.2)
}

/// What a row of the recording scan carries from the last column of a strip into the first column
/// of the next (`RowCarry`: the gap along the row, the score without it, and the score of the row
/// before at that last column), kept for every row at each boundary between strips (a cut of
/// `ScanRecord`): with the strip's top edge (the columns that the row before its first row leaves),
/// all that the rows of a tile read from outside it. Three 4-byte words of the record a row
/// (`Triple`).
// No NCBI counterpart: NCBI's rows run over every column at once (smith_waterman.c:291-331).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct CutCarry {
    gap_row: i32,
    no_row_gap: i32,
    prev_no_gap: i32,
}

impl CutCarry {
    #[inline(always)]
    fn triple(self) -> Triple {
        [self.gap_row, self.no_row_gap, self.prev_no_gap].map(|value| value as u32)
    }

    #[inline(always)]
    fn of_triple(triple: Triple) -> Self {
        let [gap_row, no_row_gap, prev_no_gap] = triple.map(|word| word as i32);
        Self {
            gap_row,
            no_row_gap,
            prev_no_gap,
        }
    }
}

/// Where the top edge of a strip's next tile is during a recording scan (`recorded_scan`), as the
/// record keeps it (`ScanRecord::top`): its discriminant, a word (strip 0's: `first_top`, a `u16`).
// No NCBI counterpart: the state of the recording scan.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[repr(u16)]
enum TopEdge {
    /// In the record: the tile above was not computed (or there is none), so the strip's columns
    /// hold no edge of this scan; a tile computed below reads the checkpoint above it (NCBI's start
    /// `{0, -gapOpen}` in the first segment, which the scan's columns hold there).
    #[default]
    Recorded = 0,
    /// In the strip's columns, computed by this scan and equal to the recorded ones.
    Same = 1,
    /// In the strip's columns, computed by this scan and not equal to the recorded ones.
    Changed = 2,
}

impl TopEdge {
    /// The edge whose discriminant is `word` (`Changed` past `Same`'s).
    #[inline(always)]
    fn of_word(word: u32) -> Self {
        match word {
            0 => Self::Recorded,
            1 => Self::Same,
            _ => Self::Changed,
        }
    }
}

/// One column (`SwGapInfo`) of a checkpoint of the record (`ScanRecord`) in 4 bytes, exactly: in
/// the low 16 bits the step, its score minus the score of the column before it (0 before the first
/// column; before a later strip's first column, that column's own score, `ScanRecord::store`), as
/// an `i16`, and in the high 16 bits the gap, its score minus its gap score, as a `u16`, both in
/// wrapping `i32` arithmetic. The score is the score before plus the step and the gap score the
/// score minus the gap, wrapping, so the code gives the column back wherever the step lies in
/// -32767..=32767 and the gap, read as a `u32`, in 0..=65535. Every other column is kept whole in
/// its checkpoint's list of escaped columns (`ScanRecord::escapes`, in column order) and coded
/// `ESCAPED_COLUMN`, whose step `i16::MIN` no coded column has. A cell's score is at least 0 and at
/// least its gap score, and at most `open + extend` below the score before it in its row (`cell`),
/// so a column escapes only where its values are far apart (huge costs or scores); the coding is
/// exact either way. One `u32`, so that `ScanRecord::store` codes and compares a column with one
/// value (its loop vectorizes).
// No NCBI counterpart: the record's form of NCBI's `SwGapInfo` (smith_waterman.c:38-43).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct CodedColumn(u32);

/// The step of an escaped column's code (`CodedColumn`).
const ESCAPED: i16 = i16::MIN;

/// The code of a column kept whole (`CodedColumn`): step `ESCAPED`, gap 0.
const ESCAPED_COLUMN: CodedColumn = CodedColumn(ESCAPED as u16 as u32);

impl CodedColumn {
    /// The code of `column` after a column whose score is `before`: `ESCAPED_COLUMN` where its
    /// step or its gap does not fit. No branch: the test is a select.
    #[inline(always)]
    fn of(column: &SwGapInfo, before: i32) -> Self {
        let step = column.no_gap.wrapping_sub(before);
        let gap = column.no_gap.wrapping_sub(column.gap_exists) as u32;
        if (-32_767..=32_767).contains(&step) & (gap <= u32::from(u16::MAX)) {
            // Both fit, as just tested.
            Self(u32::from(step as u16) | (gap << 16))
        } else {
            ESCAPED_COLUMN
        }
    }

    /// The step (the low 16 bits).
    #[inline(always)]
    fn step(self) -> i16 {
        self.0 as u16 as i16
    }

    /// The gap (the high 16 bits).
    #[inline(always)]
    fn gap(self) -> u16 {
        (self.0 >> 16) as u16
    }

    /// Whether the column is kept whole: whether the code is `ESCAPED_COLUMN`, the only code whose
    /// step is `ESCAPED` (`of`), compared whole (one compare of the `u32` in `load`'s loop).
    #[inline(always)]
    fn is_escaped(self) -> bool {
        self == ESCAPED_COLUMN
    }

    /// The column that the code (not `ESCAPED_COLUMN`) gives after a column whose score is
    /// `before`.
    #[inline(always)]
    fn column(self, before: i32) -> SwGapInfo {
        let no_gap = before.wrapping_add(i32::from(self.step()));
        SwGapInfo {
            no_gap,
            gap_exists: no_gap.wrapping_sub(i32::from(self.gap())),
        }
    }
}

/// What the recording scan keeps of its last scan of a window for the round loop's next scan of
/// it (`recorded_scan`), in tiles: segments of `step` rows by strips of `strip` subject positions
/// (`tile_shape`). For each tile its best cell (`TileBest`); for each
/// segment but the last its checkpoint, the columns (`score_vector`) after its last row, each
/// coded in 4 bytes from the column before it in its strip (`CodedColumn`; a strip's first column
/// from 0 in the first strip and from its own score in the others, which the record keeps beside)
/// or kept whole where it does not fit; for each boundary between strips its cut, the carry of
/// every row across it (`CutCarry`).
/// The cells of a tile read only its top edge (the checkpoint above it in its strip, or NCBI's
/// start `{0, -gapOpen}` in the first segment) and the cut on its left (a row's start in the first
/// strip), and give its best cell, its bottom edge and the cut on its right.
///
/// Sized at the window's first scan, on the thread's scratch, and kept for the thread's later
/// windows (`finish`): the buffers only grow. The coded columns, the cuts, the strips' top edges
/// and first scores and the tile bests past the first form's segments share one buffer of 4-byte
/// words (`words`), so that the thread keeps the largest of its windows' words, not the coded
/// columns of one window beside the cuts of another; the other tile bests, as many as the first
/// form's segments, have their buffer (`bests`), as the first form's segment bests had theirs.
/// `tile_shape` keeps the words of every window at most the first form's coded columns and its
/// list headers at most the first form's, and the record reserves the first form's capacities
/// for its words and lists before they grow (`resize_tiles`), so that a thread's record makes
/// exactly the first form's allocations over its windows, in the same order (tile bests, coded
/// columns, lists): checkpoints of at most `6 + ceil(16384 / C)` columns coded in 4 bytes (below
/// `28 * C + 65,536` bytes for C columns, up to 28 bytes a column), a segment best of 12 bytes
/// for each of at most `7 + ceil(16384 / C)` segments and a list header of 24 bytes for each
/// checkpoint (at most 393,360 bytes, under 14 KB from 30 columns), each at its largest over the
/// windows, of which a window of several strips writes only part. A query of at most 1,364
/// positions against a subject of more than 114,688 (at least 8 strips: one segment, no
/// checkpoint) writes under 1 byte a column, its cuts and tile bests; in use, with their list
/// headers, 34,350 x 34,350 (titin's length): 4 segments of 8,588 rows by 2 strips, 824,656 bytes
/// (the first form 962,064); 400 x 1,201,040: 1 segment by 74 strips of 16,231 positions (the
/// last 16,177), 351,580 bytes (the first form 33,629,384, 28 bytes a column); one thread through
/// 34,350 x 25,000 and 34,350 x 26,000: 724,480 bytes (the first form 728,264; both allocate
/// 1,400,264 bytes, the words doubling at the second window). Per thread besides: 8 bytes a
/// column kept whole, at least 32 a list, whose capacity the kept-whole lists keep from earlier
/// windows where columns did not fit. Columns fit in 4 bytes unless scores and gap costs are far
/// beyond NCBI's accepted ones: a column is coded from the column before it, as in the first
/// form, and a strip's first column from its own score, so the columns kept whole of a checkpoint
/// are among the first form's.
/// Besides the scans' own `columns * 9` bytes (`score_vector`, `letters`), which the scratch keeps.
// No NCBI counterpart: NCBI scans every row each round (redo_alignment.c:1444); the record lets
// the scan compute only the tiles a new forbidden range can change, with the same values.
#[derive(Debug, Default)]
struct ScanRecord {
    rows: usize,
    columns: usize,
    step: usize,
    strip: usize,
    /// `rows.div_ceil(step)` segments and `columns.div_ceil(strip)` strips.
    segments: usize,
    strips: usize,
    /// The bests of the window's first `kept` tiles, segment by segment and in each segment strip
    /// by strip; the bests of its later tiles are among its words.
    bests: Vec<TileBest>,
    /// The window's checkpoints, cuts, strip edges and later tile bests, in this order: the
    /// checkpoints' coded columns (`CodedColumn`), `columns` a checkpoint, `segments - 1`
    /// checkpoints from word 0; the cuts, `rows` carries a cut (`CutCarry`, a `Triple` each), the
    /// cut before strip `k` (`k >= 1`) the `(k - 1)`-th, `strips - 1` cuts from word `cuts_at`;
    /// for each strip `k >= 1`, during a scan the top edge of its next tile (`TopEdge`, a word) at
    /// word `tops_at + k - 1` and, at each checkpoint `c`, the score of its first column (`store`)
    /// at word `tops_at + (c + 1) * (strips - 1) + k - 1`; the bests of the tiles past the first
    /// `kept`, three words each (`TileBest` as a `Triple`), tile `kept + e` from word
    /// `tops_at + segments * (strips - 1) + 3 * e`. Strip 0's top edge is `first_top` and its first
    /// column is coded from 0, so that a window of one strip keeps the first form's words alone.
    words: Vec<u32>,
    cuts_at: usize,
    tops_at: usize,
    /// The top edge of strip 0's next tile during a scan.
    first_top: TopEdge,
    /// The tiles whose bests are in `bests`: the first form's segments (`ceil(rows / u)`, at most
    /// `row_segments`, 16,391), a `u16` beside `first_top` (a `u16`), so that the record is no
    /// larger for it on every target.
    kept: u16,
    /// The columns kept whole (`ESCAPED_COLUMN`) of each strip of each checkpoint, checkpoint by
    /// checkpoint, in column order.
    escapes: Vec<Vec<SwGapInfo>>,
    /// The list that `store` fills and swaps into `escapes`, the list it replaces kept for the
    /// next `store`'s (no allocation a checkpoint).
    spare: Vec<SwGapInfo>,
}

/// Grows `buffer` to `len` elements of `value` (it keeps its elements and a longer length).
fn grow<T: Clone>(buffer: &mut Vec<T>, len: usize, value: T) {
    if buffer.len() < len {
        buffer.resize(len, value);
    }
}

impl ScanRecord {
    /// Whether the record is sized for a window of `rows` query positions and `columns` subject
    /// positions.
    fn fits(&self, rows: usize, columns: usize) -> bool {
        self.rows == rows && self.columns == columns
    }

    /// Sizes the record for a window of `rows` query positions and `columns` subject positions,
    /// in the tiles of `tile_shape`.
    fn resize(&mut self, rows: usize, columns: usize) {
        let (step, strip) = tile_shape(rows, columns);
        self.resize_tiles(rows, columns, step, strip);
    }

    /// Sizes the record for a window of `rows` query positions and `columns` subject positions,
    /// in tiles of `step` rows by `strip` subject positions (both at least 1). The buffers only
    /// grow and keep the values of earlier windows: a scan of every tile then writes each tile
    /// best, each checkpoint and each cut of the window before any read of it. The buffers grow in
    /// the first form's order, tile bests, words, lists, so that a window of one strip, whose
    /// words are its checkpoints alone, sizes them as the first form did. The tile bests' buffer
    /// grows to the first form's segments (`kept`), as the first form's segment bests did, and the
    /// window's later tile bests take three words each. Before the words and the lists grow, the
    /// record reserves the first form's checkpoints for them (`first` of them: `first * columns`
    /// words, `first` lists), which the words and the lists of `tile_shape`'s tiles never pass
    /// (`record_bytes`): a `Vec` grows from its capacity and the length asked alone (to the larger
    /// of twice the capacity and that length, at least 4, where the length passes the capacity),
    /// so the three buffers reallocate exactly where the first form's did, to the same capacities,
    /// in every window of every thread, and the words' and the lists' own growth then fits.
    fn resize_tiles(&mut self, rows: usize, columns: usize, step: usize, strip: usize) {
        debug_assert!(
            i32::try_from(rows).is_ok() && i32::try_from(columns).is_ok(),
            "the window's query and subject positions are NCBI's Int4 positions"
        );
        debug_assert!(step >= 1 && strip >= 1);
        let (segments, strips) = (rows.div_ceil(step), columns.div_ceil(strip));
        self.rows = rows;
        self.columns = columns;
        self.step = step;
        self.strip = strip;
        self.segments = segments;
        self.strips = strips;
        let unit = unit_rows(rows, columns);
        let kept = rows.div_ceil(unit);
        debug_assert!(
            kept <= row_segments(columns) && row_segments(columns) <= usize::from(u16::MAX),
            "the first form's segments, at most 16,391, fit a u16"
        );
        self.kept = kept as u16;
        grow(&mut self.bests, kept, TileBest::default());
        let checkpoints = segments.saturating_sub(1);
        self.cuts_at = checkpoints * columns;
        self.tops_at = self.cuts_at + strips.saturating_sub(1) * rows * 3;
        let later_bests = (segments * strips).saturating_sub(kept);
        let first = rows.saturating_sub(1) / unit;
        self.words
            .reserve((first * columns).saturating_sub(self.words.len()));
        let words = self.later_bests_at() + 3 * later_bests;
        grow(&mut self.words, words, 0);
        let lists = checkpoints * strips;
        self.escapes
            .reserve(first.saturating_sub(self.escapes.len()));
        if self.escapes.len() < lists {
            self.escapes.resize_with(lists, Vec::new);
        }
        for escapes in &mut self.escapes[..lists] {
            escapes.clear();
        }
    }

    /// The top edge of strip `strip`'s next tile (`TopEdge`).
    #[inline(always)]
    fn top(&self, strip: usize) -> TopEdge {
        match strip.checked_sub(1) {
            None => self.first_top,
            Some(cut) => TopEdge::of_word(self.words[self.tops_at + cut]),
        }
    }

    /// Records `top` as the top edge of strip `strip`'s next tile.
    #[inline(always)]
    fn set_top(&mut self, strip: usize, top: TopEdge) {
        match strip.checked_sub(1) {
            None => self.first_top = top,
            Some(cut) => self.words[self.tops_at + cut] = top as u32,
        }
    }

    /// The word of the score of strip `strip`'s first column at checkpoint `checkpoint`, which
    /// that column is coded from (`store`), in a strip past the first; none in the first strip,
    /// whose first column is coded from 0.
    #[inline(always)]
    fn start_at(&self, checkpoint: usize, strip: usize) -> Option<usize> {
        let cut = strip.checked_sub(1)?;
        Some(self.tops_at + (checkpoint + 1) * (self.strips - 1) + cut)
    }

    /// The word of the best of tile `kept`, the first of the tiles whose bests are in `words`.
    #[inline(always)]
    fn later_bests_at(&self) -> usize {
        self.tops_at + self.segments.max(1) * self.strips.saturating_sub(1)
    }

    /// Sets the top edge of every strip's next tile to `TopEdge::Recorded`, as a scan starts.
    fn clear_tops(&mut self) {
        self.first_top = TopEdge::Recorded;
        let cuts = self.strips.saturating_sub(1);
        self.words[self.tops_at..][..cuts].fill(TopEdge::Recorded as u32);
    }

    /// The `Triple` at word `at`.
    #[inline(always)]
    fn triple(&self, at: usize) -> Triple {
        let words = &self.words[at..at + 3];
        [words[0], words[1], words[2]]
    }

    /// The carry of row `row` across cut `cut` (the boundary after strip `cut`).
    #[inline(always)]
    fn cut(&self, cut: usize, row: usize) -> CutCarry {
        CutCarry::of_triple(self.triple(self.cuts_at + 3 * (cut * self.rows + row)))
    }

    /// Records `carried` as the carry of row `row` across cut `cut`, and whether it differs from
    /// the carry recorded there.
    #[inline(always)]
    fn set_cut(&mut self, cut: usize, row: usize, carried: CutCarry) -> bool {
        let at = self.cuts_at + 3 * (cut * self.rows + row);
        let triple = carried.triple();
        let changed = self.triple(at) != triple;
        self.words[at..at + 3].copy_from_slice(&triple);
        changed
    }

    /// The best cell of tile `tile` (segment by segment, strip by strip).
    #[inline(always)]
    fn tile_best(&self, tile: usize) -> TileBest {
        match tile.checked_sub(self.kept as usize) {
            None => self.bests[tile],
            Some(later) => TileBest::of_triple(self.triple(self.later_bests_at() + 3 * later)),
        }
    }

    /// Records `best` as the best cell of tile `tile` (segment by segment, strip by strip).
    #[inline(always)]
    fn set_tile_best(&mut self, tile: usize, best: TileBest) {
        match tile.checked_sub(self.kept as usize) {
            None => self.bests[tile] = best,
            Some(later) => {
                let at = self.later_bests_at() + 3 * later;
                self.words[at..at + 3].copy_from_slice(&best.triple());
            }
        }
    }

    /// The cell where NCBI's scan of the window ends: of the tile bests, the one before every
    /// other (`TileBest::before`), from score 0.
    fn best(&self) -> TileBest {
        let mut best = TileBest::default();
        for tile in 0..self.segments * self.strips {
            let tile = self.tile_best(tile);
            if tile.before(best) {
                best = tile;
            }
        }
        best
    }

    /// Records `columns` as strip `strip` of checkpoint `checkpoint`, and whether they equal the
    /// columns recorded there before: the codes and the escaped columns are the same exactly where
    /// the columns are, the coding being one-to-one. The strip's first column is coded after a
    /// score of 0 in the first strip, as the first form's column 0, and after its own score in the
    /// others (a step of 0), which the record keeps in a word (`start_at`): every other column is
    /// coded after the column before it, as in the first form, so a column is kept whole only
    /// where the first form kept it whole. The codes come from a loop without a branch (a select a
    /// column); only a strip with an escaped column reads its columns again, to list those. One
    /// call a tile, out of line (as `load`); the loop vectorizes, each column's code and its
    /// compare being one `u32`.
    #[inline(never)]
    fn store(&mut self, checkpoint: usize, strip: usize, columns: &[SwGapInfo]) -> bool {
        let start = checkpoint * self.columns + strip * self.strip;
        let (mut same, mut escaped) = (true, false);
        let mut before = 0;
        if let (Some(at), Some(first)) = (self.start_at(checkpoint, strip), columns.first()) {
            before = first.no_gap;
            same = self.words[at] == before as u32;
            self.words[at] = before as u32;
        }
        let codes = &mut self.words[start..][..columns.len()];
        for (code, column) in codes.iter_mut().zip(columns) {
            let new = CodedColumn::of(column, before);
            before = column.no_gap;
            escaped |= new.is_escaped();
            same &= *code == new.0;
            *code = new.0;
        }
        self.spare.clear();
        if escaped {
            self.spare.extend(
                columns
                    .iter()
                    .zip(codes.iter())
                    .filter(|(_, code)| CodedColumn(**code).is_escaped())
                    .map(|(&column, _)| column),
            );
        }
        let escapes = &mut self.escapes[checkpoint * self.strips + strip];
        same &= *escapes == self.spare;
        std::mem::swap(escapes, &mut self.spare);
        same
    }

    /// Writes strip `strip` of checkpoint `checkpoint`, as `store` recorded it, into `columns`.
    /// Out of line: inlined into the scan, its loop kept two counters, 14 instructions a column
    /// instead of 13 (psiblast and blastp `-use_sw_tback`, callgrind).
    #[inline(never)]
    fn load(&self, checkpoint: usize, strip: usize, columns: &mut [SwGapInfo]) {
        let start = checkpoint * self.columns + strip * self.strip;
        let codes = &self.words[start..][..columns.len()];
        let mut escapes = self.escapes[checkpoint * self.strips + strip].iter();
        let mut before = self
            .start_at(checkpoint, strip)
            .map_or(0, |at| self.words[at] as i32);
        for (column, &code) in columns.iter_mut().zip(codes) {
            let code = CodedColumn(code);
            *column = if code.is_escaped() {
                *escapes.next().expect("`store` lists every escaped column")
            } else {
                code.column(before)
            };
            before = column.no_gap;
        }
    }

    /// Ends the window's use of the record at the end of its round loop: the record becomes that
    /// of the empty window (no tile, as `resize` sizes it), so no later window with a row or a
    /// subject position reads the window's tiles (`fits` fails for it) and a window of neither
    /// scans no tile; the thread keeps its memory for the record of its next window.
    fn finish(&mut self) {
        self.resize_tiles(0, 0, 1, 1);
    }
}

/// The column of a score row that subject letter `letter` reads, in the scans (`SwScratch::scan`)
/// and in the redo's test of the first cell (`redo1::smith_waterman`): the letter. The letters
/// are NCBIstdaa, below `BLASTAA_SIZE` (the query's encoding, masked letters as X), which a debug
/// build checks, so that an encoding change fails the tests; a release build keeps the read
/// inside the row (at its last column) where NCBI would read past its row.
#[inline(always)]
pub(crate) fn row_column(letter: u8) -> usize {
    debug_assert!(
        usize::from(letter) < BLASTAA_SIZE,
        "subject letter {letter} is not NCBIstdaa"
    );
    usize::from(letter).min(BLASTAA_SIZE - 1)
}

/// The slots of a row as the scans read it (`ScanRow`): one for each value of a byte.
const ROW_SLOTS: usize = 256;

/// The letter of a forbidden cell (`forbid_cells`): its slot of `ScanRow` holds `i32::MIN`.
const FORBIDDEN_LETTER: u8 = u8::MAX;

// No letter of the alphabet reads the forbidden slot: the build fails if the alphabet reaches it.
const _: () = assert!(FORBIDDEN_LETTER as usize >= BLASTAA_SIZE);

/// The score row that a scan reads: the row's `BLASTAA_SIZE` scores, then zeros, one slot for each
/// value of a byte, so that a letter of `SwScratch::scan` (below `BLASTAA_SIZE`, `row_column`)
/// reads its own column with no bound check and no mask. One local array for each scan, whose
/// first `BLASTAA_SIZE` slots each row overwrites (`load`): the cell loop reads it from the stack,
/// which leaves the register of its address free.
///
/// The slot of `FORBIDDEN_LETTER` holds `i32::MIN`: a forbidden cell's diagonal is then
/// `prev + i32::MIN` for the score `prev` of the column in the row before, which is never
/// negative, so the diagonal is negative without overflow and `max(diagonal, 0)` is 0. NCBI gives
/// a forbidden cell the diagonal `COMPO_SCORE_MIN` before the same floor at 0, so the cell's
/// value is the same. Every row of a scan, with forbidden ranges or without, runs the same cell
/// with no test.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:303-317
struct ScanRow([i32; ROW_SLOTS]);

impl ScanRow {
    #[inline(always)]
    fn new() -> Self {
        let mut slots = [0; ROW_SLOTS];
        slots[usize::from(FORBIDDEN_LETTER)] = i32::MIN;
        Self(slots)
    }

    /// The scores of `row` in the first slots; the other slots keep theirs.
    #[inline(always)]
    fn load(&mut self, row: &[i32; BLASTAA_SIZE]) -> &[i32; ROW_SLOTS] {
        self.0[..BLASTAA_SIZE].copy_from_slice(row);
        &self.0
    }
}

impl SwScratch {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// `scoreVector` of `length` columns, each `{0, -gapOpen}`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:81-85
    ///
    /// With it the subject's letters as the scans read them (`ScanRow`).
    fn scan(&mut self, subject: &[u8], gap_open: i32) -> SwScan<'_> {
        let (letters, score_vector, _) = self.scan_recorded(subject, gap_open);
        (letters, score_vector)
    }

    /// `scan` with the recording scan's record (`ScanRecord`).
    fn scan_recorded(
        &mut self,
        subject: &[u8],
        gap_open: i32,
    ) -> (&mut [u8], &mut [SwGapInfo], &mut ScanRecord) {
        let length = subject.len();
        self.score_vector.clear();
        self.score_vector.resize(
            length,
            SwGapInfo {
                no_gap: 0,
                gap_exists: -gap_open,
            },
        );
        self.letters.clear();
        // `row_column` is below `BLASTAA_SIZE`, so the cast keeps it.
        self.letters
            .extend(subject.iter().map(|&letter| row_column(letter) as u8));
        (&mut self.letters, &mut self.score_vector, &mut self.record)
    }
}

/// The subject's letters and the columns of one scan (`SwScratch::scan`).
type SwScan<'a> = (&'a mut [u8], &'a mut [SwGapInfo]);

/// Writes `FORBIDDEN_LETTER` (`forbid` true) at the subject positions that the forbidden ranges
/// `ranges` of one query position hold among those of `letters` and `subject`, which start at
/// subject position `offset`, or the subject's own letters back (false), so that the
/// row's cells read `i32::MIN` there (`ScanRow`). NCBI's cell instead tests its subject position
/// against each range of the query position, both ends included; a position in any range is
/// forbidden. The ranges here are the same, so the same cells are forbidden.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:303-317
fn forbid_cells(
    letters: &mut [u8],
    subject: &[u8],
    offset: usize,
    ranges: &[(i32, i32)],
    forbid: bool,
) {
    // Window positions, below `i32::MAX` (`ScanRecord::resize_tiles`).
    let (offset, last) = (offset as i64, letters.len() as i64 - 1);
    for &(start, end) in ranges {
        let (start, end) = (
            (i64::from(start) - offset).max(0),
            (i64::from(end) - offset).min(last),
        );
        if start <= end {
            let (start, end) = (start as usize, end as usize);
            if forbid {
                letters[start..=end].fill(FORBIDDEN_LETTER);
            } else {
                for (letter, &original) in
                    letters[start..=end].iter_mut().zip(&subject[start..=end])
                {
                    // `row_column` is below `BLASTAA_SIZE`, so the cast keeps it.
                    *letter = row_column(original) as u8;
                }
            }
        }
    }
}

/// `Blast_ForbiddenRanges`: for each query position, the subject ranges `[start, end]` (both
/// ends included) that the scans do not align it to, in the order they were pushed.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/composition_adjustment/smith_waterman.h:44-53
#[derive(Debug, Default)]
pub(crate) struct ForbiddenRanges {
    is_empty: bool,
    /// `ranges[f]` with its `numForbidden[f]` pairs; `capacity` is the vector's length.
    ranges: Vec<Vec<(i32, i32)>>,
    /// The cells whose ranges may have changed since the round loop's last recording scan
    /// (`recorded_scan`): every cell, except between that scan and the next one.
    // No NCBI counterpart: NCBI's round loop scans every row (redo_alignment.c:1444).
    changed: ChangedCells,
}

/// The positions `first..=last` (none when `first > last`).
// No NCBI counterpart: the cells the recording scan computes again (`ChangedCells`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Span {
    first: usize,
    last: usize,
}

impl Span {
    const ALL: Self = Self {
        first: 0,
        last: usize::MAX,
    };
    const NONE: Self = Self {
        first: usize::MAX,
        last: 0,
    };

    /// The span from the fewer of the firsts to the larger of the lasts.
    fn extend(&mut self, first: usize, last: usize) {
        self.first = self.first.min(first);
        self.last = self.last.max(last);
    }

    /// Whether the span holds one of the positions `first..end`.
    #[inline(always)]
    fn meets(self, first: usize, end: usize) -> bool {
        self.first < end && first <= self.last
    }
}

/// The cells of the query positions `rows` and the subject positions `columns`: a rectangle that
/// holds every cell whose forbidden test may have changed (`ForbiddenRanges::changed`).
// No NCBI counterpart: the cells the recording scan computes again.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ChangedCells {
    rows: Span,
    columns: Span,
}

impl ChangedCells {
    const ALL: Self = Self {
        rows: Span::ALL,
        columns: Span::ALL,
    };
    const NONE: Self = Self {
        rows: Span::NONE,
        columns: Span::NONE,
    };
}

impl Default for ChangedCells {
    fn default() -> Self {
        Self::ALL
    }
}

impl ForbiddenRanges {
    pub(crate) fn new() -> Self {
        Self {
            is_empty: true,
            ranges: Vec::new(),
            changed: ChangedCells::ALL,
        }
    }

    /// `Blast_ForbiddenRangesInitialize`: `capacity` query positions without ranges (NCBI
    /// allocates them once for each call of the redo, with the query's length).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:473-500
    pub(crate) fn initialize(&mut self, capacity: usize) {
        self.ranges.truncate(capacity);
        self.ranges.resize_with(capacity, Vec::new);
        self.clear();
    }

    /// `Blast_ForbiddenRangesClear`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:505-512
    pub(crate) fn clear(&mut self) {
        for ranges in &mut self.ranges {
            ranges.clear();
        }
        self.is_empty = true;
        // A new window (or no window): nothing of it is recorded (`ScanRecord`).
        self.changed = ChangedCells::ALL;
    }

    /// `Blast_ForbiddenRangesPush`: the subject range `[match_start, match_end]` for each query
    /// position from `query_start` up to, not including, `query_end`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:516-540
    pub(crate) fn push(
        &mut self,
        query_start: i32,
        query_end: i32,
        match_start: i32,
        match_end: i32,
    ) {
        for f in query_start..query_end {
            self.ranges[f as usize].push((match_start, match_end));
        }
        self.is_empty = false;
        // The cells that the range forbids (`forbid_cells`): none without a query position or a
        // subject position from 0.
        if query_start < query_end && match_start <= match_end && match_end >= 0 {
            // `query_start >= 0`: the loop above indexed it; `match_end >= 0`, tested.
            let (first, last) = (query_start as usize, query_end as usize - 1);
            self.changed.rows.extend(first, last);
            self.changed
                .columns
                .extend(match_start.max(0) as usize, match_end as usize);
        }
    }

    /// After the round loop's recording scan: no cell changed since (LOSAT_X_SWINC).
    // No NCBI counterpart (see `changed`).
    fn scanned(&mut self) {
        self.changed = ChangedCells::NONE;
    }

    /// The ranges of query position `query_pos` (none while `isEmpty`).
    #[inline(always)]
    fn at(&self, query_pos: usize) -> &[(i32, i32)] {
        if self.is_empty {
            &[]
        } else {
            &self.ranges[query_pos]
        }
    }
}

/// `Blast_SmithWatermanScoreOnly`'s results: the score and the right-hand ends (`*score`,
/// `*matchSeqEnd`, `*queryEnd`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SwEnd {
    pub(crate) score: i32,
    pub(crate) match_end: usize,
    pub(crate) query_end: usize,
}

/// `Blast_SmithWatermanFindStart`'s results: the score and the left-hand ends (`*score_out`,
/// `*matchSeqStart`, `*queryStart`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SwStart {
    pub(crate) score: i32,
    pub(crate) match_start: usize,
    pub(crate) query_start: usize,
}

/// The values of a scan's cells (`cell`): `i32`, whose maxima are `cmov_max`, or, in the scans
/// compiled for AVX2 (`score_only_avx2`, `find_start_avx2`), `Lane0`, whose maxima are `pmaxsd`.
/// Both compute the same integers: an addition wraps as `i32`'s does in the release build, and
/// `larger` is the signed maximum.
trait CellValue: Copy {
    fn of(value: i32) -> Self;
    fn get(self) -> i32;
    fn plus(self, other: Self) -> Self;
    fn larger(self, other: Self) -> Self;
}

impl CellValue for i32 {
    #[inline(always)]
    fn of(value: i32) -> Self {
        value
    }

    #[inline(always)]
    fn get(self) -> i32 {
        self
    }

    #[inline(always)]
    fn plus(self, other: Self) -> Self {
        self + other
    }

    #[inline(always)]
    fn larger(self, other: Self) -> Self {
        cmov_max(self, other)
    }
}

/// A cell's value in lane 0 of an SSE register, in the scans compiled for AVX2: each maximum is one
/// `pmaxsd` (ports 0 and 1) where `cmov_max` takes a `cmp` and a `cmovl` (`cmovl` on ports 0 and 6
/// only), so the cells' operations share the ALU ports less. The scalar cell is bound by its ALU
/// operations (ws, X4-mt kernel benchmark, 230.7 million cells: about 2.85 of them a cycle in every
/// form of the cell tried), and this one takes 1.090 G cycles where `i32`'s takes 1.387 G.
///
/// Invariant: a `Lane0` is made only where the CPU has AVX2, in `score_only_avx2` and
/// `find_start_avx2` (which run only where `is_x86_feature_detected!("avx2")` holds) or in a test
/// under the same detection. Its cells need SSE4.1 (`pmaxsd`) at least; AVX2 is the gate because
/// it is the one x86-64 fast level of the project's SIMD policy (2026-10-14), so each scan has one
/// compiled form for it, and only CPUs with AVX2 were measured. A CPU with SSE4.1 or AVX but not
/// AVX2 runs the `i32` cells, with the same values.
#[cfg(target_arch = "x86_64")]
#[derive(Debug, Clone, Copy)]
struct Lane0(core::arch::x86_64::__m128i);

#[cfg(target_arch = "x86_64")]
impl CellValue for Lane0 {
    #[inline(always)]
    fn of(value: i32) -> Self {
        // SAFETY: SSE2, which every x86-64 CPU has (the target's baseline).
        Self(unsafe { core::arch::x86_64::_mm_cvtsi32_si128(value) })
    }

    #[inline(always)]
    fn get(self) -> i32 {
        // SAFETY: SSE2, which every x86-64 CPU has (the target's baseline).
        unsafe { core::arch::x86_64::_mm_cvtsi128_si32(self.0) }
    }

    #[inline(always)]
    fn plus(self, other: Self) -> Self {
        // SAFETY: SSE2, which every x86-64 CPU has (the target's baseline).
        Self(unsafe { core::arch::x86_64::_mm_add_epi32(self.0, other.0) })
    }

    #[inline(always)]
    fn larger(self, other: Self) -> Self {
        // SAFETY: `pmaxsd` is SSE4.1, which AVX2 includes, and a `Lane0` exists only where the
        // CPU has AVX2 (the type's invariant).
        Self(unsafe { core::arch::x86_64::_mm_max_epi32(self.0, other.0) })
    }
}

/// The gap costs as the scans' cells use them (`cell`), from NCBI's `gapOpen` (`open` below) and
/// `gapExtend` (`extend`), negated, so that a cell adds them (`opaque`).
#[derive(Debug, Clone, Copy)]
struct CellCosts<V> {
    /// `-(open + extend)`: NCBI's `newGapCost`, negated.
    open_extend: V,
    /// `-extend`.
    extend: V,
    /// `-(extend + min(open, 0))`: what the gap along the row takes from one cell to the next in
    /// the form that `cell` computes it.
    row_extend: V,
    /// `-max(open, 0)`: the gap along the row before a row's first cell in that form.
    row_start: V,
}

impl<V: CellValue> CellCosts<V> {
    #[inline(always)]
    fn new(gap_open: i32, gap_extend: i32) -> Self {
        Self {
            open_extend: V::of(opaque(-(gap_open + gap_extend))),
            extend: V::of(opaque(-gap_extend)),
            row_extend: V::of(opaque(-(gap_extend + gap_open.min(0)))),
            row_start: V::of(-gap_open.max(0)),
        }
    }
}

/// `value`, with how it was computed hidden from the compiler: an empty `asm!` on x86-64, the value
/// itself on other targets. A cell adds the negated gap costs (`CellCosts`), and x86-64 adds into a
/// new register (`lea`) where a value must stay for later: the score of the row before for the
/// next cell's diagonal, and the cell's score without the gap along the row for the next cell's
/// gap. LLVM turns `x + (-c)` back into `x - c` when it sees the negation, and copies `x` before
/// such a subtraction (ws, X4-mt kernel benchmark, 230.7 million cells: 6.02 G instructions
/// against 6.25 G).
#[inline(always)]
fn opaque(value: i32) -> i32 {
    #[cfg(target_arch = "x86_64")]
    {
        let mut value = value;
        // SAFETY: no instruction (an assembler comment that names the register): the register
        // keeps the value; no memory, stack or flags are touched.
        unsafe {
            core::arch::asm!(
                "/* {value:e} */",
                value = inout(reg) value,
                options(pure, nomem, nostack, preserves_flags),
            );
        }
        value
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        value
    }
}

/// What a cell of the scans passes on to the next cell of its row (`cell`).
#[derive(Debug, Clone, Copy)]
struct RowCarry<V> {
    /// The cell's gap along the row (`G` at `cell`; NCBI's `prevScoreGapMatchSeq`).
    gap_row: V,
    /// The cell's score without the gap along the row (`D` at `cell`).
    no_row_gap: V,
    /// The cell's column in the row before (NCBI's `prevScoreNoGapMatchSeq`).
    prev_no_gap: V,
}

impl<V: CellValue> RowCarry<V> {
    /// Before the row's first cell (`D(-1) = 0` and `G(-1) = -max(open, 0)` at `cell`).
    #[inline(always)]
    fn start(costs: CellCosts<V>) -> Self {
        Self {
            gap_row: costs.row_start,
            no_row_gap: V::of(0),
            prev_no_gap: V::of(0),
        }
    }

    /// The carry that a cut kept (`CutCarry`).
    #[inline(always)]
    fn from_cut(cut: CutCarry) -> Self {
        Self {
            gap_row: V::of(cut.gap_row),
            no_row_gap: V::of(cut.no_row_gap),
            prev_no_gap: V::of(cut.prev_no_gap),
        }
    }

    /// The carry as a cut keeps it (`CutCarry`).
    #[inline(always)]
    fn cut(self) -> CutCarry {
        CutCarry {
            gap_row: self.gap_row.get(),
            no_row_gap: self.no_row_gap.get(),
            prev_no_gap: self.prev_no_gap.get(),
        }
    }
}

/// One cell of the scans: NCBI's cell with its values computed in another order. `substitution`
/// is the row's score of the subject letter (`i32::MIN` for a forbidden cell, `ScanRow`); the
/// result is the cell's score.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:291-331
/// (the cells of the basic scans, :96-119 and :190-213, are those lines without the forbidden
/// test).
///
/// NCBI's cell `j` of a row takes its gap along the row `G(j) = max(S(j-1) - (open + extend),
/// G(j-1) - extend)` from the score `S(j-1)` of the cell before it, its gap down the column
/// `C(j)` from the column, and scores `S(j) = max(diag(j), 0, G(j), C(j))` (the diagonal is
/// `COMPO_SCORE_MIN` in a forbidden cell); its `if` tests are maxima of integers, whose order
/// changes no value. With `D(j) = max(diag(j), 0, C(j))`, `S(j-1) = max(D(j-1), G(j-1))`, so
/// `G(j) = max(D(j-1) - (open + extend), G(j-1) - (open + extend), G(j-1) - extend)`, which is
/// `max(D(j-1) - (open + extend), G(j-1) - (extend + min(open, 0)))` for every integer `open`.
/// Computed so, the gap along the row goes from one cell to the next through one addition and
/// one maximum, and the cell's score, which only the column, the best cell and the next cell's
/// `D` read, leaves that chain (in NCBI's order it runs through two maxima). Before a row's first
/// cell NCBI has `S(-1) = 0` and `G(-1) = -open`, so `G(0) = -(open + extend)`; the start
/// `D(-1) = 0`, `G(-1) = -max(open, 0)` (`RowCarry::start`) gives the same `G(0)`.
///
/// No value overflows where NCBI's order does not: `D(j-1) - (open + extend)` lies between
/// `0 - (open + extend)` and `S(j-1) - (open + extend)`, both of which NCBI computes;
/// `G(j-1) - (extend + min(open, 0))` is NCBI's `G(j-1) - extend` where `open >= 0`, and where
/// `open < 0` lies between `G(j-1) - extend` and `S(j-1) - (open + extend)`; at a row's start the
/// sum is NCBI's `-(open + extend)` and `-max(open, 0)` is `-open` or 0. The negated costs are
/// representable (each cost is above `i32::MIN`), and `x + (-c)` overflows where `x - c` does.
/// A forbidden cell's diagonal is `prev + i32::MIN` (`ScanRow`), negative for every column score
/// `prev >= 0`, so `max(diagonal, 0)` is NCBI's `max(COMPO_SCORE_MIN, 0)`, 0.
#[inline(always)]
fn cell<V: CellValue>(
    carry: &mut RowCarry<V>,
    column: &mut SwGapInfo,
    substitution: i32,
    costs: CellCosts<V>,
) -> i32 {
    carry.gap_row = carry
        .gap_row
        .plus(costs.row_extend)
        .larger(carry.no_row_gap.plus(costs.open_extend));
    let no_gap = V::of(column.no_gap);
    let continue_gap_score = V::of(column.gap_exists)
        .plus(costs.extend)
        .larger(no_gap.plus(costs.open_extend));
    let diagonal = carry.prev_no_gap.plus(V::of(substitution));
    let no_row_gap = diagonal.larger(V::of(0)).larger(continue_gap_score);
    let score = no_row_gap.larger(carry.gap_row).get();
    carry.no_row_gap = no_row_gap;
    carry.prev_no_gap = no_gap;
    column.no_gap = score;
    column.gap_exists = continue_gap_score.get();
    score
}

/// The larger of `a` and `b` by a conditional move on x86-64. The cell's maxima depend on the
/// scores, so a branch for them is mispredicted about every other cell, and LLVM's x86 back end
/// turns some of them into branches in this loop whatever the source's form: `max` and `if`
/// (the review's build took 1.1 to 1.9 times NCBI's time, PS11c-3 review S5), and also
/// `core::hint::select_unpredictable(a < b, b, a)`, built from which the gap along the row and
/// the maximum with 0 still became `jg` and `jle`, and the scans took 2.6 to 3.6 times as long
/// as with this `asm!` (PS11c-3 fix round 2, ws, 3 rounds: q40 x rps_mini `-evalue 1000` 18.7 s
/// against 7.0 s, NCBI 23.2 s; rpstest_le 67.7 s against 18.9 s, NCBI 24.7 s; WSSV x prof_rps
/// 21.5 s against 6.3 s, NCBI 6.5 s). With the cell of X4-mt (`cell`), `max` still made more
/// instructions and cycles (ws, X4-mt kernel benchmark: 7.86 G instructions and 1.67 G cycles
/// against 7.40 G and 1.58 G). NCBI's build keeps conditional moves and `pmaxsd`; on a CPU with
/// AVX2 the scans take `pmaxsd` too (`Lane0`), and this serves the other x86-64 CPUs. Other
/// targets take `max`. The value is `max(a, b)` on every target.
#[inline(always)]
fn cmov_max(a: i32, b: i32) -> i32 {
    #[cfg(target_arch = "x86_64")]
    {
        let mut larger = a;
        // SAFETY: two instructions on the two registers given (`cmp`, then `cmovl`: `larger`
        // takes `b` where `larger < b`, signed); no memory or stack is touched, and the flags
        // that `cmp` sets are clobbered as `asm!` assumes by default.
        unsafe {
            core::arch::asm!(
                "cmp {larger:e}, {b:e}",
                "cmovl {larger:e}, {b:e}",
                larger = inout(reg) larger,
                b = in(reg) b,
                options(pure, nomem, nostack),
            );
        }
        larger
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        a.max(b)
    }
}

/// One row of the score-only scan (subject positions up) after the cells of the rows before it,
/// whose best score is `best`: the row's first cell above it and its score, if any (the recording
/// scan asks from the best of the rows before it in its tile: `TileBest`). `letters` and
/// `row` are as `ScanRow` says. Two cells for each pass of the loop: the
/// loop's own count, test and jump, and the moves of the carried values between registers, come
/// once for two cells (ws, X4-mt kernel benchmark: 6.25 G instructions and 1.42 G cycles against
/// 7.17 G and 1.52 G for one cell a pass).
#[inline(always)]
fn score_only_row<V: CellValue>(
    letters: &[u8],
    row: &[i32; ROW_SLOTS],
    score_vector: &mut [SwGapInfo],
    costs: CellCosts<V>,
    best: i32,
) -> Option<(i32, usize)> {
    score_only_cells(
        letters,
        row,
        score_vector,
        costs,
        best,
        &mut RowCarry::start(costs),
    )
}

/// The cells of `score_only_row` at the subject positions of `letters` (positions from the
/// slice's start), after the cells before them, which leave `carry` (a row's start, or a cut of
/// `ScanRecord`); `carry` is left as the slice's last cell leaves it.
#[inline(always)]
fn score_only_cells<V: CellValue>(
    letters: &[u8],
    row: &[i32; ROW_SLOTS],
    score_vector: &mut [SwGapInfo],
    costs: CellCosts<V>,
    mut best: i32,
    carry: &mut RowCarry<V>,
) -> Option<(i32, usize)> {
    let mut found = None;
    let length = letters.len();
    let (pairs, last_letter) = letters.as_chunks::<2>();
    let (columns, last_column) = score_vector[..length].as_chunks_mut::<2>();
    for (pair, (&[letter0, letter1], [column0, column1])) in pairs.iter().zip(columns).enumerate() {
        let score = cell(carry, column0, row[usize::from(letter0)], costs);
        if score > best {
            best = score;
            found = Some((best, 2 * pair));
        }
        let score = cell(carry, column1, row[usize::from(letter1)], costs);
        if score > best {
            best = score;
            found = Some((best, 2 * pair + 1));
        }
    }
    if let (Some(&letter), Some(column)) = (last_letter.first(), last_column.first_mut()) {
        let score = cell(carry, column, row[usize::from(letter)], costs);
        if score > best {
            best = score;
            found = Some((best, length - 1));
        }
    }
    found
}

/// One row of the find-start scan (subject positions from `match_end` down) after the rows before
/// it, whose best score is `best`: the row's last new best cell and its score, if any, and whether
/// the best score reached `score_in` (the scan stops there). Two cells for each pass of the loop,
/// as `score_only_row`.
#[inline(always)]
fn find_start_row<V: CellValue>(
    letters: &[u8],
    row: &[i32; ROW_SLOTS],
    score_vector: &mut [SwGapInfo],
    match_end: usize,
    costs: CellCosts<V>,
    mut best: i32,
    score_in: i32,
) -> (Option<(i32, usize)>, bool) {
    let mut found = None;
    let mut carry = RowCarry::start(costs);
    // The positions `0..=match_end` in pairs from the top; with an odd count, position 0 is the
    // last cell, alone.
    let (first_letter, pairs) = letters[..=match_end].as_rchunks::<2>();
    let (first_column, columns) = score_vector[..=match_end].as_rchunks_mut::<2>();
    let base = first_letter.len();
    for (pair, (&[letter0, letter1], [column0, column1])) in
        pairs.iter().zip(columns).enumerate().rev()
    {
        let score = cell(&mut carry, column1, row[usize::from(letter1)], costs);
        if score > best {
            best = score;
            found = Some((best, base + 2 * pair + 1));
        }
        if best >= score_in {
            return (found, true);
        }
        let score = cell(&mut carry, column0, row[usize::from(letter0)], costs);
        if score > best {
            best = score;
            found = Some((best, base + 2 * pair));
        }
        if best >= score_in {
            return (found, true);
        }
    }
    if let (Some(&letter), Some(column)) = (first_letter.first(), first_column.first_mut()) {
        let score = cell(&mut carry, column, row[usize::from(letter)], costs);
        if score > best {
            best = score;
            found = Some((best, 0));
        }
        if best >= score_in {
            return (found, true);
        }
    }
    (found, false)
}

/// `Blast_SmithWatermanScoreOnly`: the score of the locally optimal alignment of the
/// `query_length` query positions (rows `rows(0)`, `rows(1)`, ...) with `subject`, and its last
/// cell, the first of the best cells in the scan (query positions up, then subject positions
/// up), avoiding `forbidden`. `gap_open` and `gap_extend` are NCBI's (a gap of `k` letters costs
/// `gap_open + k * gap_extend`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:243-341,545-575
// One call per scan, out of line: the row loop keeps its values in registers. On a CPU with AVX2
// the scan compiled for it runs (`score_only_avx2`); both compute the same values.
#[inline(never)]
pub(crate) fn smith_waterman_score_only<'r, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwEnd
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2, which `score_only_avx2`'s `#[target_feature]` needs.
        return unsafe {
            score_only_avx2(
                subject,
                query_length,
                rows,
                gap_open,
                gap_extend,
                forbidden,
                scratch,
            )
        };
    }
    score_only_scan::<i32, F>(
        subject,
        query_length,
        rows,
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    )
}

/// `smith_waterman_score_only` compiled for AVX2, its cells in `Lane0`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn score_only_avx2<'r, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwEnd
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    score_only_scan::<Lane0, F>(
        subject,
        query_length,
        rows,
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    )
}

/// The score-only scan (`smith_waterman_score_only`) with its cells in `V`.
#[inline(always)]
fn score_only_scan<'r, V: CellValue, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwEnd
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    let (letters, score_vector) = scratch.scan(subject, gap_open);
    let costs = CellCosts::<V>::new(gap_open, gap_extend);
    let mut scan_row = ScanRow::new();
    let mut best_score = 0;
    let mut best_query_pos = 0;
    let mut best_match_seq_pos = 0;
    for query_pos in 0..query_length {
        let row = scan_row.load(rows(query_pos));
        let ranges = forbidden.at(query_pos);
        forbid_cells(letters, subject, 0, ranges, true);
        let found = score_only_row::<V>(letters, row, score_vector, costs, best_score);
        forbid_cells(letters, subject, 0, ranges, false);
        if let Some((score, match_seq_pos)) = found {
            best_score = score;
            best_query_pos = query_pos;
            best_match_seq_pos = match_seq_pos;
        }
    }
    SwEnd {
        score: best_score.max(0),
        match_end: best_match_seq_pos,
        query_end: best_query_pos,
    }
}

/// `smith_waterman_score_only` in the round loop of a window that can scan again after its first
/// round (`window.hspcnt > 1`, LOSAT_X_SWINC): the same end, and the cells it computed. It records
/// what a later scan of the window reads (`ScanRecord`) and computes only the tiles that the
/// ranges pushed since its last scan of the window can change (`ForbiddenRanges::changed`), every
/// tile at the window's first scan (`recorded_scan`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:243-341
// One call per scan, out of line, as `smith_waterman_score_only`. On a CPU with AVX2 the scan
// compiled for it runs (`recorded_scan_avx2`); both compute the same values.
#[inline(never)]
fn smith_waterman_score_only_recorded<'r, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> (SwEnd, usize)
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2, which `recorded_scan_avx2`'s `#[target_feature]` needs.
        return unsafe {
            recorded_scan_avx2(
                subject,
                query_length,
                rows,
                gap_open,
                gap_extend,
                forbidden,
                scratch,
            )
        };
    }
    recorded_scan::<i32, F>(
        subject,
        query_length,
        rows,
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    )
}

/// `smith_waterman_score_only_recorded` compiled for AVX2, its cells in `Lane0`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn recorded_scan_avx2<'r, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> (SwEnd, usize)
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    recorded_scan::<Lane0, F>(
        subject,
        query_length,
        rows,
        gap_open,
        gap_extend,
        forbidden,
        scratch,
    )
}

/// The recording scan (`smith_waterman_score_only_recorded`) with its cells in `V`: the cells of
/// `score_only_scan` (the same cells, from the best of the tile's rows before each row), in tiles
/// of `ScanRecord`, each tile's best, the checkpoints and the cuts kept there. It computes every
/// tile at the window's first scan and otherwise only the tiles that the ranges pushed since its
/// last scan of the window can change; the result is the scan of every row's either way:
///
/// - A cell reads only the cell above it, the cell to its left and the cell up and to the left
///   (`cell`; NCBI's `scoreVector[j]`, `prevScoreNoGap` and `newScore`/`prevScoreGap`, each row
///   restarting the values carried along it), so a tile's cells depend only on its rows' scores
///   and forbidden ranges, its top edge (the columns that the row before its first row leaves in
///   its strip) and the cut on its left (what each of its rows carries in, `CutCarry`, the
///   score of the row before at the column before included); its first segment's top edge is
///   NCBI's start `{0, -gapOpen}` and its first strip's rows start as NCBI's rows do.
/// - The pushed ranges forbid cells of the rectangle `ForbiddenRanges::changed` only. A tile that
///   does not meet it and whose top edge and left cut equal those of the last scan has the same
///   cells, best, bottom edge and right cut as at the last scan: those recorded. The scan visits
///   the tiles segment by segment from the segment of the rectangle's first row, and in each
///   segment strip by strip from the strip of its first column (the tiles above or to the left
///   of those keep their inputs); it computes a tile that meets the rectangle, whose top edge the
///   tile above, computed in this scan, left unequal to the recorded checkpoint (`TopEdge`), or
///   whose left cut the tile to its left, computed in this scan, left unequal to the recorded cut,
///   and records the tile's best, bottom edge and right cut. Every other tile keeps its record.
/// - NCBI's result is the first cell, in row order and then subject order, whose score is above
///   0 and above every cell before it (strict `>`): the cell with the largest score above 0 and,
///   among those, the smallest query position and then subject position, which the tile bests
///   give (`TileBest`).
/// - A window of one strip (every window of at most 16,384 columns or of 1 row, and others where
///   `tile_shape` takes the first form) computes the rows from the checkpoint before the first
///   changed row to the first checkpoint after the last one whose columns equal the recorded ones,
///   segment by segment, as a record of checkpoints alone does.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:276-339
#[inline(always)]
fn recorded_scan<'r, V: CellValue, F>(
    subject: &[u8],
    query_length: usize,
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> (SwEnd, usize)
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    let (letters, score_vector, record) = scratch.scan_recorded(subject, gap_open);
    let costs = CellCosts::<V>::new(gap_open, gap_extend);
    let columns = subject.len();
    let fits = record.fits(query_length, columns);
    debug_assert!(
        fits || forbidden.changed == ChangedCells::ALL,
        "a scan of some cells follows a scan of the same window"
    );
    let changed = if fits {
        forbidden.changed
    } else {
        record.resize(query_length, columns);
        ChangedCells::ALL
    };
    let (step, strip) = (record.step, record.strip);
    let (segments, strips) = (record.segments, record.strips);
    record.clear_tops();
    let mut scan_row = ScanRow::new();
    let mut computed = 0;
    let first_strip = (changed.columns.first / strip).min(strips);
    // Whether a tile of the segment before, computed in this scan, left its bottom edge unequal to
    // the recorded one: whether a top edge is `TopEdge::Changed`.
    let mut edge_changed = false;
    for segment in (changed.rows.first / step).min(segments)..segments {
        let (first_row, end_row) = (segment * step, ((segment + 1) * step).min(query_length));
        // Below the changed rectangle, a tile is computed only from a changed top edge or from a
        // left cut that a tile computed to its left changed: with no top edge changed, no later
        // tile is computed, and the scan ends (with one strip, at the first checkpoint after the
        // last changed row whose columns equal the recorded ones).
        if first_row > changed.rows.last && !edge_changed {
            break;
        }
        edge_changed = false;
        let rows_meet = changed.rows.meets(first_row, end_row);
        // Whether the tile to the left, computed in this scan, changed its right cut.
        let mut left_changed = false;
        for strip_index in first_strip..strips {
            let (first_column, end_column) = (
                strip_index * strip,
                ((strip_index + 1) * strip).min(columns),
            );
            let top = record.top(strip_index);
            if !(left_changed
                || top == TopEdge::Changed
                || (rows_meet && changed.columns.meets(first_column, end_column)))
            {
                record.set_top(strip_index, TopEdge::Recorded);
                continue;
            }
            let tile_columns = &mut score_vector[first_column..end_column];
            if top == TopEdge::Recorded && segment > 0 {
                record.load(segment - 1, strip_index, tile_columns);
            }
            let tile_letters = &mut letters[first_column..end_column];
            let tile_subject = &subject[first_column..end_column];
            let mut best = TileBest::default();
            let mut cut_changed = false;
            for query_pos in first_row..end_row {
                let row = scan_row.load(rows(query_pos));
                let ranges = forbidden.at(query_pos);
                forbid_cells(tile_letters, tile_subject, first_column, ranges, true);
                let mut carry = if strip_index == 0 {
                    RowCarry::start(costs)
                } else {
                    RowCarry::from_cut(record.cut(strip_index - 1, query_pos))
                };
                let found = score_only_cells::<V>(
                    tile_letters,
                    row,
                    tile_columns,
                    costs,
                    best.score,
                    &mut carry,
                );
                forbid_cells(tile_letters, tile_subject, first_column, ranges, false);
                if let Some((score, match_seq_pos)) = found {
                    best = TileBest {
                        score,
                        // Below the window's lengths, which `resize_tiles` checked fit an `i32`.
                        query_pos: query_pos as i32,
                        match_seq_pos: (first_column + match_seq_pos) as i32,
                    };
                }
                if strip_index + 1 < strips {
                    cut_changed |= record.set_cut(strip_index, query_pos, carry.cut());
                }
            }
            computed += (end_row - first_row) * (end_column - first_column);
            record.set_tile_best(segment * strips + strip_index, best);
            let same = segment + 1 == segments || record.store(segment, strip_index, tile_columns);
            record.set_top(
                strip_index,
                if same {
                    TopEdge::Same
                } else {
                    TopEdge::Changed
                },
            );
            edge_changed |= !same;
            left_changed = cut_changed;
        }
    }
    let best = record.best();
    let end = SwEnd {
        score: best.score,
        // Positions (at least 0).
        match_end: best.match_seq_pos as usize,
        query_end: best.query_pos as usize,
    };
    (end, computed)
}

// No NCBI counterpart (the cells the score-only scan computes; it changes no value):
// LOSAT_X_SWINC, in the strict set (on unless `LOSAT_X_SWINC=0`, which runs the scan of every row,
// `smith_waterman_score_only`, at every round).
/// Whether the round loop's windows that can scan again record their scans and compute only the
/// tiles that changed since the last scan of the window (`smith_waterman_score_only_recorded`).
fn x_swinc() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_SWINC"))
}

// No NCBI counterpart: counters (with the `xstats` feature) of the round loop's score-only scans,
// the cells they computed and the cells of their windows, for the line at exit; they change no
// value.
static X_SWINC_SCANS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_SWINC_CELLS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_SWINC_FULL_CELLS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// LOSAT_X_SWINC: with LOSAT_X_STATS, the `[X_STATS] SWINC scans=N cells=C full_cells=F` line at
/// exit (only when N is not zero): the round loop's score-only scans, the cells they computed and
/// the cells a scan of every row computes.
// No NCBI counterpart: prints counters; it does not change any value NCBI computes.
pub(crate) fn x_swinc_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_none() {
        return;
    }
    let load =
        |counter: &std::sync::atomic::AtomicU64| counter.load(std::sync::atomic::Ordering::Relaxed);
    let scans = load(&X_SWINC_SCANS);
    if scans > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] SWINC scans={scans} cells={} full_cells={}",
            load(&X_SWINC_CELLS),
            load(&X_SWINC_FULL_CELLS)
        );
    }
}

/// `Blast_SmithWatermanFindStart`: the first cell of the alignment that ends at `(query_end,
/// match_end)` with the score `score_in` (`Blast_SmithWatermanScoreOnly`'s), from the scan of the
/// reversed sequences that starts there (query positions down, then subject positions down) and
/// stops at the first cell where the best score reaches `score_in`, avoiding `forbidden`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:380-454
// One call per scan, out of line: the row loop keeps its values in registers. On a CPU with AVX2
// the scan compiled for it runs (`find_start_avx2`); both compute the same values.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn smith_waterman_find_start<'r, F>(
    subject: &[u8],
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    match_end: usize,
    query_end: usize,
    score_in: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwStart
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    #[cfg(target_arch = "x86_64")]
    if std::is_x86_feature_detected!("avx2") {
        // SAFETY: the CPU has AVX2, which `find_start_avx2`'s `#[target_feature]` needs.
        return unsafe {
            find_start_avx2(
                subject, rows, gap_open, gap_extend, match_end, query_end, score_in, forbidden,
                scratch,
            )
        };
    }
    find_start_scan::<i32, F>(
        subject, rows, gap_open, gap_extend, match_end, query_end, score_in, forbidden, scratch,
    )
}

/// `smith_waterman_find_start` compiled for AVX2, its cells in `Lane0`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
fn find_start_avx2<'r, F>(
    subject: &[u8],
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    match_end: usize,
    query_end: usize,
    score_in: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwStart
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    find_start_scan::<Lane0, F>(
        subject, rows, gap_open, gap_extend, match_end, query_end, score_in, forbidden, scratch,
    )
}

/// The find-start scan (`smith_waterman_find_start`) with its cells in `V`.
#[inline(always)]
fn find_start_scan<'r, V: CellValue, F>(
    subject: &[u8],
    rows: F,
    gap_open: i32,
    gap_extend: i32,
    match_end: usize,
    query_end: usize,
    score_in: i32,
    forbidden: &ForbiddenRanges,
    scratch: &mut SwScratch,
) -> SwStart
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE],
{
    // The scan reads subject positions `match_end` down to 0; a subject without letters has no
    // alignment to start (no caller asks: it has no HSP).
    if subject.is_empty() {
        return SwStart {
            score: 0,
            match_start: 0,
            query_start: 0,
        };
    }
    let (letters, score_vector) = scratch.scan(subject, gap_open);
    let costs = CellCosts::<V>::new(gap_open, gap_extend);
    let mut scan_row = ScanRow::new();
    let mut best_score = 0;
    let mut best_query_pos = 0;
    let mut best_match_seq_pos = 0;
    for query_pos in (0..=query_end).rev() {
        let row = scan_row.load(rows(query_pos));
        let ranges = forbidden.at(query_pos);
        forbid_cells(letters, subject, 0, ranges, true);
        let (found, reached) = find_start_row::<V>(
            letters,
            row,
            score_vector,
            match_end,
            costs,
            best_score,
            score_in,
        );
        forbid_cells(letters, subject, 0, ranges, false);
        if let Some((score, match_seq_pos)) = found {
            best_score = score;
            best_query_pos = query_pos;
            best_match_seq_pos = match_seq_pos;
        }
        if reached {
            break;
        }
    }
    SwStart {
        score: best_score.max(0),
        match_start: best_match_seq_pos,
        query_start: best_query_pos,
    }
}

/// The memory of NCBI's Smith-Waterman round loop that the redo keeps from one window to the next
/// (`smith_waterman_redo_window`): the forbidden ranges (NCBI's thread-local `forbidden_tld`) and
/// the scans' memory (`scoreVector`).
#[derive(Debug)]
pub(crate) struct SwRounds {
    forbidden: ForbiddenRanges,
    scan: SwScratch,
}

impl Default for SwRounds {
    // No ranges (`ForbiddenRanges::new`: `isEmpty` true, as `clear` leaves them at each window).
    fn default() -> Self {
        Self {
            forbidden: ForbiddenRanges::new(),
            scan: SwScratch::new(),
        }
    }
}

/// What the Smith-Waterman redo keeps from one match to the next: the round loop's memory, one
/// owner for BLASTP's and RPS-BLAST's redo (`rounds`), and the caller's own memory of its windows
/// (`window`: RPS-BLAST's copy of the subject between NCBI's two sentinels, BLASTP's rows of the
/// adjusted square matrix and its X-drop traceback's memory).
#[derive(Debug, Default)]
pub(crate) struct SwRedoScratch<W> {
    pub(crate) rounds: SwRounds,
    pub(crate) window: W,
}

impl<W: Default> SwRedoScratch<W> {
    pub(crate) fn new() -> Self {
        Self::default()
    }
}

/// `s_EvalueFromScore`: the e-value of a Smith-Waterman score in the redo's significance test.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:943-947
pub(crate) fn evalue_from_score(score: i32, lambda: f64, log_k: f64, searchsp: f64) -> f64 {
    searchsp * (-(lambda * f64::from(score)) + log_k).glibc_exp()
}

/// The significance test of a round (redo_alignment.c:1456-1474, cited at
/// `smith_waterman_redo_window`).
#[derive(Debug, Clone, Copy)]
pub(crate) enum SwSignificance {
    /// With linked HSPs (`do_link_hsps`): `aSwScore` is at least `params->cutoff_s`.
    CutoffScore(i32),
    /// Otherwise the e-value of the score (`s_EvalueFromScore` with the redo's scaled `Lambda`,
    /// `logK` and the query's `eff_search_space`) below `params->cutoff_e` (`-evalue`), and before
    /// the query's first alignment the heap test (`BlastCompo_HeapWouldInsert`).
    Evalue {
        lambda: f64,
        log_k: f64,
        searchsp: f64,
        cutoff_e: f64,
    },
}

impl SwSignificance {
    /// The e-value of `score` (`None` with linked HSPs) and whether it passes the threshold.
    fn test(self, score: i32) -> (Option<f64>, bool) {
        match self {
            Self::CutoffScore(cutoff_s) => (None, score >= cutoff_s),
            Self::Evalue {
                lambda,
                log_k,
                searchsp,
                cutoff_e,
            } => {
                let evalue = evalue_from_score(score, lambda, log_k, searchsp);
                (Some(evalue), evalue < cutoff_e)
            }
        }
    }
}

/// One window of the Smith-Waterman redo as the round loop reads it: NCBI's `subject.data - 1`
/// (the sentinel before the window's letters, then the `subject_length` letters and a sentinel;
/// `ALIGN_EX` reads it so), the window's query length and the score rows of its positions (a PSSM's
/// `pssm[queryPos]`, or a square matrix's `matrix[query[queryPos]]`: one row source of the kernels),
/// the gap costs and the window's count of preliminary HSPs (`window->hspcnt`).
pub(crate) struct SwWindow<'a, F> {
    pub(crate) subject_from_sentinel: &'a [u8],
    pub(crate) subject_length: usize,
    pub(crate) query_length: usize,
    pub(crate) rows: F,
    pub(crate) gap_open: i32,
    pub(crate) gap_extend: i32,
    pub(crate) hspcnt: usize,
}

/// The traceback of a Smith-Waterman alignment (`s_SWFindFinalEndsUsingXdrop`): its extents from
/// the start in the query and the subject (`*queryAlignmentExtent`, `*matchAlignmentExtent`), the
/// X-drop alignment's score and its edit script (`pssm_search::gapalign::pssm_sw_xdrop_traceback`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SwXdropTraceback {
    pub(crate) query_extent: i32,
    pub(crate) match_extent: i32,
    pub(crate) score: i32,
    pub(crate) edit_script: Vec<crate::common::GapEditOp>,
}

/// An alignment of the round loop, in the window's coordinates (`queryStart`, the updated
/// `queryEnd`, `matchStart`, the updated `matchEnd` of `s_NewAlignmentUsingXdrop`), with the X-drop
/// score and edit script; the caller adds the window's offsets, its frame and matrix rule
/// (`BlastCompo_AlignmentNew`, blast_kappa.c:1858-1876).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SwAlignment {
    pub(crate) score: i32,
    pub(crate) query_start: i32,
    pub(crate) query_end: i32,
    pub(crate) match_start: i32,
    pub(crate) match_end: i32,
    pub(crate) edit_script: Vec<crate::common::GapEditOp>,
}

/// What the round loop of one window gives (`smith_waterman_redo_window`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum SwWindowRedo {
    /// The window's alignments in the order the rounds made them (NCBI prepends each one to
    /// `alignments[query_index]`, so its list starts with the last).
    Alignments(Vec<SwAlignment>),
    /// NCBI's failed redo: a significant alignment whose X-drop traceback has no operation
    /// (`GapEditScriptNew` of 0 operations gives NULL, `s_NewAlignmentUsingXdrop` returns -1); NCBI
    /// frees the match's alignments and returns -1 (redo_alignment.c:1542-1548).
    Failed,
    /// NCBI's redo that does not end: a significant score of 0 in a window of two or more HSPs
    /// whose first query position scores the subject's first letter above 0 (see
    /// `smith_waterman_redo_window`); NCBI makes that one-cell alignment until an allocation fails.
    Endless,
}

/// The round loop of one window of `Blast_RedoOneMatchSmithWaterman`, after its composition
/// adjustment, for the square matrix of BLASTP's and TBLASTN's windows and RPS-BLAST's PSSM: the
/// score-only scan, the significance test (`significance`; before the query's first alignment also
/// `would_insert(evalue, score)`, NCBI's `BlastCompo_HeapWouldInsert` of the query's heap), the start
/// scan, the X-drop traceback from the start
/// (`traceback((query_start, query_end), (match_start, match_end), score)`, NCBI's
/// `new_xdrop_align`), and for a window of two or more HSPs the range of each alignment made
/// forbidden and the next round. The forbidden ranges are set to the window's query length
/// (NCBI's `Blast_ForbiddenRangesInitialize` with the queries' longest length, every range of the
/// window inside of it) and cleared.
///
/// The query's first alignment is the first alignment of the match's call for that query (NCBI
/// asks while the query's list of alignments is empty), not of the window: `query_had_none` says
/// that the query had no alignment when the window started (true for one window per query, as
/// BLASTP's and RPS-BLAST's protein windows are; TBLASTN's translated windows of one query follow
/// each other in one call), and the heap is asked only while that holds and the window has made
/// none.
///
/// The regime of a significant score of 0 is decided at the window's first significant round. When
/// the score of 0 passes the threshold (the e-value of 0 from `s_EvalueFromScore`, `searchsp` times
/// `K`, is below `cutoff_e`, or 0 is at least `cutoff_s`) and the window has two or more HSPs,
/// every round is significant (a later score is at least 0, its e-value at most that of 0, and the
/// heap is asked at the first round only), and every round of a positive score forbids its start
/// cell, which was free and whose diagonal step is positive (the reverse scan's first best comes
/// from the diagonal), so the loop makes every positive alignment and comes to a round of score 0.
/// That round's score-only scan ends at (0, 0) (`bestQueryPos` and `bestMatchSeqPos` are 0, a best
/// only for `>`), its find-start stops at (0, 0) (its test that `bestScore` is at least `score_in`,
/// here 0), and `s_SWFindFinalEndsUsingXdrop` aligns the 1 x 1 rectangle there: the first query
/// position's row against the subject's first letter (after SEG). A positive score makes one
/// substitution, prepends it and pushes `[0, 1]` onto row 0 again, which changes no score the scan
/// sees (every cell scores 0 already): the next round is the same, and NCBI makes it until an
/// allocation fails (`Endless`). Otherwise `ALIGN_EX` makes no operation, `GapEditScriptNew` of 0
/// operations gives NULL, the X-drop callback returns -1 and NCBI frees the match's alignments
/// (`Failed`). Both outcomes follow from the cell, so they are answered at the first round, without
/// the rounds. With one HSP the loop makes one round, whose score of 0 (all cells 0 or less) also
/// fails, at its traceback.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1438-1529
/// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/smith_waterman.c:437-446
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:428-432
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/gapinfo.c:61-62
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1856-1876
///
/// RPS-BLAST's redo asks the heap with the round's score; the square matrix's match body asks it
/// with the round's end (`smith_waterman_redo_window_from`), which it keeps where its caller leaves
/// the test open, and resumes the window there.
// Generic over the caller's rows, heap and traceback: one instance per redo (the square matrix's
// match body, `smith_waterman_match`, and RPS-BLAST's), each on the Smith-Waterman path only.
#[inline]
pub(crate) fn smith_waterman_redo_window<'r, F, H, T>(
    window: &SwWindow<'_, F>,
    significance: SwSignificance,
    query_had_none: bool,
    mut would_insert: H,
    traceback: T,
    rounds: &mut SwRounds,
) -> SwWindowRedo
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE] + Copy,
    H: FnMut(f64, i32) -> bool,
    T: FnMut((usize, usize), (usize, usize), i32) -> SwXdropTraceback,
{
    smith_waterman_redo_window_from(
        window,
        significance,
        query_had_none,
        None,
        |evalue, end: SwEnd| would_insert(evalue, end.score),
        traceback,
        rounds,
    )
}

/// The round loop of one window (`smith_waterman_redo_window`), its heap test asked with the round's
/// e-value and end (`would_insert(evalue, end)`, whose score is the one NCBI's test reads), from
/// `resumed` where given: the end of the window's first round, which an earlier call of the window
/// scanned (its score significant) and whose heap test has been answered TRUE since. The loop then
/// goes on from that round's start scan, without its score-only scan and its tests, which gave that
/// end and that answer; the rounds after it are the loop's own. A caller resumes so only with the
/// window as the earlier call had it (the same subject range, rows, gap costs and HSP count; the
/// query without an alignment before the window). `None`: the window's first round scans.
// One instance per caller of the square matrix's match body and per RPS-BLAST's redo (through
// `smith_waterman_redo_window`).
pub(crate) fn smith_waterman_redo_window_from<'r, F, H, T>(
    window: &SwWindow<'_, F>,
    significance: SwSignificance,
    query_had_none: bool,
    resumed: Option<SwEnd>,
    would_insert: H,
    traceback: T,
    rounds: &mut SwRounds,
) -> SwWindowRedo
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE] + Copy,
    H: FnMut(f64, SwEnd) -> bool,
    T: FnMut((usize, usize), (usize, usize), i32) -> SwXdropTraceback,
{
    let redo = window_rounds(
        window,
        significance,
        query_had_none,
        resumed,
        would_insert,
        traceback,
        rounds,
    );
    // Only the window's own rounds read its record (`ScanRecord`): the thread keeps the record's
    // memory for its next window (each buffer keeps its own largest size: the bound is in the
    // `ScanRecord` doc), but no window reads another's record.
    rounds.scan.record.finish();
    redo
}

/// The rounds of `smith_waterman_redo_window_from`'s window.
// One call, from `smith_waterman_redo_window_from`, which ends the window's record after it.
#[inline(always)]
fn window_rounds<'r, F, H, T>(
    window: &SwWindow<'_, F>,
    significance: SwSignificance,
    query_had_none: bool,
    resumed: Option<SwEnd>,
    mut would_insert: H,
    mut traceback: T,
    rounds: &mut SwRounds,
) -> SwWindowRedo
where
    F: Fn(usize) -> &'r [i32; BLASTAA_SIZE] + Copy,
    H: FnMut(f64, SwEnd) -> bool,
    T: FnMut((usize, usize), (usize, usize), i32) -> SwXdropTraceback,
{
    let letters = &window.subject_from_sentinel[1..=window.subject_length];
    let rows = window.rows;
    // The window's scans. A window of one preliminary HSP makes one round: the loop ends after its
    // first alignment (`window.hspcnt <= 1` below; NCBI redo_alignment.c:1517,1529), so no later
    // round reads a record, and its scan is the scan of every row that records nothing
    // (`smith_waterman_score_only`), as is every scan with `LOSAT_X_SWINC=0` (the previous path).
    // Every other window records its scans (`smith_waterman_score_only_recorded`), whatever its
    // size: the choice is the loop's own test of whether a round can follow, not a rule on sizes.
    let recorded = window.hspcnt > 1 && x_swinc();
    rounds.forbidden.initialize(window.query_length);
    rounds.forbidden.clear();
    let mut alignments: Vec<SwAlignment> = Vec::new();
    let mut resumed = resumed;
    loop {
        let end = if let Some(end) = resumed.take() {
            // The first round as the earlier call left it: significant, its heap test TRUE.
            debug_assert!(
                query_had_none && significance.test(end.score).1,
                "a resumed round is a first round whose heap test was asked"
            );
            end
        } else {
            let (end, computed) = if recorded {
                let scanned = smith_waterman_score_only_recorded(
                    letters,
                    window.query_length,
                    rows,
                    window.gap_open,
                    window.gap_extend,
                    &rounds.forbidden,
                    &mut rounds.scan,
                );
                rounds.forbidden.scanned();
                scanned
            } else {
                let end = smith_waterman_score_only(
                    letters,
                    window.query_length,
                    rows,
                    window.gap_open,
                    window.gap_extend,
                    &rounds.forbidden,
                    &mut rounds.scan,
                );
                (end, window.query_length * letters.len())
            };
            crate::utils::xstats::add(&X_SWINC_SCANS, 1);
            crate::utils::xstats::add(&X_SWINC_CELLS, computed as u64);
            crate::utils::xstats::add(
                &X_SWINC_FULL_CELLS,
                (window.query_length * letters.len()) as u64,
            );
            let (evalue, mut alignment_is_significant) = significance.test(end.score);
            if let (Some(evalue), true) = (evalue, query_had_none && alignments.is_empty()) {
                alignment_is_significant = alignment_is_significant && would_insert(evalue, end);
            }
            if !alignment_is_significant {
                break;
            }
            end
        };
        // The regime of a significant score of 0 (see above), at the first round.
        if alignments.is_empty() && window.hspcnt > 1 && significance.test(0).1 {
            // `ALIGN_EX`'s cell (1, 1): row 0 (`query_offset` is `queryStart` less 1) against
            // `B[1]`, the subject's first letter (the sentinel when it has none).
            let first_letter = window.subject_from_sentinel.get(1).copied().unwrap_or(0);
            let first_cell = if window.query_length == 0 {
                0
            } else {
                rows(0)[row_column(first_letter)]
            };
            return if first_cell > 0 {
                SwWindowRedo::Endless
            } else {
                SwWindowRedo::Failed
            };
        }
        let start = smith_waterman_find_start(
            letters,
            rows,
            window.gap_open,
            window.gap_extend,
            end.match_end,
            end.query_end,
            end.score,
            &rounds.forbidden,
            &mut rounds.scan,
        );
        let traced = traceback(
            (start.query_start, end.query_end),
            (start.match_start, end.match_end),
            end.score,
        );
        // An X-drop alignment without operations has no edit script (`GapEditScriptNew` of 0
        // operations gives NULL): the redo of the match fails and frees the match's alignments.
        if traced.edit_script.is_empty() {
            return SwWindowRedo::Failed;
        }
        let query_start = start.query_start as i32;
        let match_start = start.match_start as i32;
        let query_end = query_start + traced.query_extent;
        let match_end = match_start + traced.match_extent;
        alignments.push(SwAlignment {
            score: traced.score,
            query_start,
            query_end,
            match_start,
            match_end,
            edit_script: traced.edit_script,
        });
        if window.hspcnt <= 1 {
            break;
        }
        // A significant score of 0 is decided above, so this round's score is positive and its
        // range forbids its free start cell: the loop ends.
        debug_assert!(end.score > 0);
        rounds
            .forbidden
            .push(query_start, query_end, match_start, match_end);
    }
    SwWindowRedo::Alignments(alignments)
}

#[cfg(test)]
#[path = "smith_waterman_tests.rs"]
mod tests;
