//! The order of one query's hits and HSPs in the pairwise report (outfmt 0) with `-sorthits` and
//! `-sorthsps` (NCBI's `CAlignFormatUtil::SortSeqalignForSortableFormat`), shared by BLASTN,
//! BLASTP, BLASTX, TBLASTN and TBLASTX, and the values that the description table's columns of
//! `-sorthits` read.
//!
//! NCBI sorts `std::list`s with comparators of which some are not strict weak orders (`>=`, and
//! the percent-identity comparators on a list with an HSP without identities) and some sort the
//! HSP lists of both hits they compare as a side effect, so the order is the one that the C++
//! library's list sort gives with that comparator: `list_sort` hands the comparator the same
//! elements in the same order (as observed with g++ 13), and the comparators keep their side
//! effects on the hits' HSP orders.

use std::cell::Cell;

use super::pairwise::PairwiseHit;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2910-2988
/// `-sorthits` and `-sorthsps` as the pairwise report reads them (NCBI's `m_HitsSortOption` and
/// `m_HspsSortOption`; `None` is NCBI's -1, the option not given). psiblast and rpsblast keep the
/// default: their applications do not hand the options to the formatter
/// (`psiblast_app.cpp:502`, `rpsblast_app.cpp:187` set the line length only).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReportSort {
    /// `-sorthits` (0 to 4).
    pub hits: Option<u8>,
    /// `-sorthsps` (0 to 4).
    pub hsps: Option<u8>,
}

impl ReportSort {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1522-1530
    /// Whether the report sorts each query's hits (when either `m_HitsSortOption` or `m_HspsSortOption`
    /// is positive): a value of 0 (by E-value, the order of the search's results) sorts nothing.
    pub fn sorts(&self) -> bool {
        self.sorts_hits() || self.hsps.is_some_and(|hsps| hsps > 0)
    }

    /// Whether the report puts each query's hits in another order than the search's (`-sorthits`
    /// 1 to 4, `sort_query_hits`): `-sorthsps` alone orders the HSPs of each hit only.
    pub fn sorts_hits(&self) -> bool {
        self.hits.is_some_and(|hits| hits > 0)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:518-522
    /// Whether the description table shows the total score, query cover and identity columns:
    /// `-sorthits` is given, at any value (0 too).
    pub fn shows_columns(&self) -> bool {
        self.hits.is_some()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:518-522,1522-1530
    /// Whether the report reads the HSPs' `HspScores` (the Seq-aligns' identities,
    /// `PairwiseHit::seqalign_num_ident`): it sorts (`sorts`) or shows the columns
    /// (`shows_columns`). Without either the report reads none of them, and TBLASTX does not
    /// copy its HSPs' identities for it (`tblastx::report::seqalign_identities`).
    pub(crate) fn reads_hsp_scores(&self) -> bool {
        self.sorts() || self.shows_columns()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:813-848
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:252-264
/// The values of one HSP that the sorts and the description table's columns read: its scores
/// (`GetAlnScores`: the bit score, the E-value, `e_value` or the linked set's `sum_e`, which the
/// report shows, and the Seq-align's `num_ident`, the engine's identities, which every HSP's
/// Seq-align carries, `blast_seqalign.cpp:1199-1203`, `PairwiseHit::seqalign_num_ident`, not the
/// identities of the displayed rows), its alignment length in columns of letters (TBLASTX's in
/// amino acids) and what NCBI reads of the 0-based ranges of the query and the subject that
/// `GetSeqStart`, `GetSeqStop` and `GetSeqRange` give (BLASTX's and TBLASTX's query and TBLASTN's
/// subject in nucleotides): the query's `CRange<TSeqPos>` that the query cover reads, from its
/// `query_from` up to its `query_to_open`, and the starts that the HSP sorts read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct HspScores {
    pub(crate) bits: f64,
    pub(crate) evalue: f64,
    pub(crate) num_ident: i64,
    pub(crate) length: i64,
    /// `GetFrom` of the query's range after `GetMasterCoverage`'s swap of a range whose `From`
    /// lies above its `To` (a `TSeqPos`).
    pub(crate) query_from: u64,
    /// `GetToOpen` of that range (a `TSeqPos`: its `To` plus 1 wraps to 0 at 2^32 - 1); the range
    /// is empty, of length 0, where it is not above `query_from` (`CRange::GetLength`).
    pub(crate) query_to_open: u64,
    /// The lesser of the query's `GetSeqStart` and `GetSeqStop` as NCBI's `int`, which
    /// `SortHspByMasterStartAscending` reads (2^32 - 2 is -2).
    pub(crate) query_sort_start: i64,
    /// The lesser of the subject's `GetSeqStart` and `GetSeqStop`, which
    /// `SortHspBySubjectStartAscending` reads (`subject_sort_start`: -2 for the empty range).
    pub(crate) subject_sort_start: i64,
    /// The HSP's Seq-align is a Std-seg that NCBI cannot convert to a Dense-seg
    /// (`PairwiseEdge::unconverted`): `GetAlignmentLength` of it throws, which the sorts that
    /// read it record (`SortedHits::unconverted_read`); `length` is then not read by anything,
    /// unless `untranslated`.
    pub(crate) unconverted: bool,
    /// The unconverted HSP's Std-seg converts to a Dense-seg (`CreateDensegFromStdseg`) and only
    /// TBLASTX's translation of it (`CreateTranslatedDensegFromNADenseg`) throws: `GetAlignmentLength`
    /// throws only with NCBI's `kTranslation`, and without it is `length`, the columns of that
    /// Dense-seg (`alignment_length`).
    pub(crate) untranslated: bool,
    /// The rows (query, subject) of the HSP's Std-seg Seq-align whose `GetSeqRange` throws (a
    /// row of Seq-ids that are not one, or of no letters): the sorts that read such a row record
    /// it (`SortedHits::unconverted_read`); its range here is then not read by anything.
    pub(crate) unread_rows: [bool; 2],
    /// The `seq_` scores of the HSP's Seq-align do not read (`GetSeqAlignSetCalcParamsFromASN`
    /// throws: `blast_formatter`'s `ReadAlign::table_values`): the sort by percent identity, which
    /// reads those of each hit's first HSP, records it (`SortedHits::unconverted_read`).
    pub(crate) unread_table: bool,
    /// The scores of the HSP's Seq-align do not read (`GetAlnScores` throws: `blast_formatter`'s
    /// `ReadAlign::scores`, a value of the other kind): each comparator that reads them records it
    /// (`SortedHits::unconverted_read`); `bits`, `evalue` and `num_ident` are then not read.
    pub(crate) unread_scores: bool,
    /// The `seq_evalue` and `seq_percent_identity` of the HSP's Seq-align
    /// (`GetSeqAlignSetCalcParamsFromASN`, -1 where it has none: `blast_formatter`'s
    /// `ReadAlign::table_values`; -1 for every search's): the sort by percent identity
    /// (`-sorthits 3`) compares hits by those of their first HSPs.
    pub(crate) seq_evalue: f64,
    pub(crate) seq_percent_identity: f64,
}

/// The 1-based ranges `(from, to)` of an HSP's rows (query, subject) as its Seq-align stores
/// them, where they are not those of its row (`HspScores::of`), `None` for a row that is.
pub(crate) type GivenRowRanges = [Option<(usize, usize)>; 2];

/// What the Seq-aligns of an archive give of a query's HSPs that their rows do not hold, each
/// list by HSP index (`HspIndex`) in increasing order (`blast_formatter`'s
/// `pairwise::PairwiseConfig::seq_scores` and `PairwiseConfig::row_ranges`); none for a search's
/// report (`GivenScores::search`). [`GivenScores::scores`] is the one reader of the values of an
/// HSP's report row (`PairwiseHit`) for the report's sorts, the models of their reads and the
/// description table's columns (`blast_formatter`'s models of NCBI's sorted reads read the
/// Seq-align itself, `pairwise::SortValues`; a search's read models read its own HSPs).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct GivenScores<'a> {
    /// The `seq_evalue` and `seq_percent_identity` of the HSPs whose Seq-aligns carry either
    /// (`HspScores::seq_evalue`).
    pub(crate) seq_scores: &'a [(u32, [f64; 2])],
    /// The ranges of the rows of the HSPs whose Seq-aligns store other ranges than their rows'
    /// ends say (`seqalign_read::PairDenseg::stored_ranges`).
    pub(crate) row_ranges: &'a [(u32, GivenRowRanges)],
    /// Whether the report is a search's whose Seq-aligns are Dense-diags
    /// (`seqalign::writes_dense_diags`): each HSP is read as one ([`HspScores::of_dense_diag`]).
    /// False for an archive's, whose Seq-aligns each say what they are (`row_ranges`).
    pub(crate) dense_diags: bool,
}

impl GivenScores<'_> {
    /// No values given (the report of a search whose Seq-aligns are no Dense-diags).
    pub(crate) const NONE: GivenScores<'static> = GivenScores::search(false);

    /// A search's report, whose Seq-aligns are Dense-diags or not (`dense_diags`,
    /// `seqalign::writes_dense_diags`).
    pub(crate) const fn search(dense_diags: bool) -> GivenScores<'static> {
        GivenScores {
            seq_scores: &[],
            row_ranges: &[],
            dense_diags,
        }
    }

    /// The values of the HSP whose row is `hit` and whose index (`HspIndex`) `index` gives (asked
    /// only where values are given): [`HspScores::of`] its row, or that of its Dense-diag
    /// (`dense_diags`), with its rows' ranges and its `seq_` scores where they are given.
    pub(crate) fn scores(
        &self,
        hit: &PairwiseHit,
        index: impl FnOnce() -> Option<usize>,
    ) -> HspScores {
        if self.dense_diags {
            return HspScores::of_dense_diag_row(hit);
        }
        if self.seq_scores.is_empty() && self.row_ranges.is_empty() {
            return HspScores::of(hit);
        }
        let Some(index) = index().and_then(|index| u32::try_from(index).ok()) else {
            return HspScores::of(hit);
        };
        let ranges = given_value(self.row_ranges, index).unwrap_or([None; 2]);
        HspScores::of_rows(hit, ranges).with_seq_scores(given_value(self.seq_scores, index))
    }
}

/// The value of HSP `index` in `list` (by HSP index, increasing), `None` where it has none.
fn given_value<T: Copy>(list: &[(u32, T)], index: u32) -> Option<T> {
    list.binary_search_by_key(&index, |&(at, _)| at)
        .ok()
        .map(|at| list[at].1)
}

/// What a sort's comparator read of an HSP where NCBI's read throws (`SortedHits::unconverted_read`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FailedRead {
    /// `GetAlignmentLength` of an unconverted HSP (`HspScores::unconverted`): the error of its
    /// conversion to a Dense-seg.
    Length,
    /// `GetSeqRange` of the row (0 the query's, 1 the subject's) that does not read
    /// (`HspScores::unread_rows`): that range's error.
    Range(usize),
    /// `GetSeqAlignSetCalcParamsFromASN` of a hit whose first HSP's `seq_` scores do not read
    /// (`HspScores::unread_table`): their error.
    Scores,
    /// `GetAlnScores` of an HSP whose scores do not read (`HspScores::unread_scores`): their error.
    AlnScores,
}

impl HspScores {
    /// The values of the HSP of `hit`: the range of each row that `GetSeqRange` reads of its
    /// Seq-align (`seqalign::row_seq_range` of the 1-based coordinates that the report shows,
    /// from <= to after the swap of a minus strand; a translated row of a plus frame that runs
    /// from its high end, the least and greatest nucleotide of its Std-seg's intervals), or the
    /// `TSeqPos` range of a BLASTN `-db` HSP whose Seq-align query start is below 0. The report's
    /// readers read it through [`GivenScores::scores`], which gives an archive's ranges where its
    /// Seq-align stores other ranges than the row's ends say.
    pub(crate) fn of(hit: &PairwiseHit) -> Self {
        Self::of_rows_with(hit, Self::of_row_ranges)
    }

    /// [`Self::of`] with the 1-based ranges of the rows that `given` gives in place of the row's
    /// (`GivenScores::scores`, `blast_formatter` only; no BLASTN `-db` HSP whose query start is
    /// below 0 has any), read on the cold path ([`Self::of_descending_rows`]).
    fn of_rows(hit: &PairwiseHit, given: GivenRowRanges) -> Self {
        Self::of_rows_with(hit, |hit| Self::of_descending_rows(hit, given))
    }

    /// The values of the HSP of `hit` ([`Self::of`], [`Self::of_rows`]), whose rows' ranges and
    /// row values `rows` reads.
    #[inline(always)]
    fn of_rows_with(hit: &PairwiseHit, rows: impl FnOnce(&PairwiseHit) -> Self) -> Self {
        if let Some(untranslated) = hit.edge.as_unconverted() {
            return Self {
                unconverted: true,
                untranslated,
                ..rows(hit)
            };
        }
        if let Some((query_start, query_len)) = hit.left_of_record() {
            return Self::of_dense_diag(
                hit.hit.bit_score,
                hit.hit.e_value,
                hit.seqalign_num_ident,
                hit.hit.length,
                [
                    u64::from(query_start as u32),
                    row_start((hit.hit.s_start, hit.hit.s_end)),
                ],
                u64::from(query_len),
            );
        }
        rows(hit)
    }

    /// The values of the HSP of `hit`, a row of a search whose Seq-aligns are Dense-diags
    /// (`GivenScores::dense_diags`): [`Self::of_dense_diag_hit`], or the Dense-diag of a BLASTN
    /// `-db` HSP whose Seq-align query start is below 0.
    fn of_dense_diag_row(hit: &PairwiseHit) -> Self {
        Self::of_rows_with(hit, |hit| {
            Self::of_dense_diag_hit(&hit.hit, hit.seqalign_num_ident)
        })
    }

    /// The values of the HSP of `hit` from its rows' ranges ([`Self::of`]): its ends
    /// ([`Self::of_hit`]), unless a plus-frame row starts above its end (`plus_row_descends`; of
    /// a search's, only a length-0 BLASTX `-window_size 0` HSP's): [`Self::of_descending_rows`].
    #[inline(always)]
    fn of_row_ranges(hit: &PairwiseHit) -> Self {
        use crate::report::serial::seqalign::plus_row_descends;
        let h = &hit.hit;
        let plus = |frame: Option<i8>| frame.is_some_and(|f| f > 0);
        if plus_row_descends((h.q_start, h.q_end), plus(hit.query_frame))
            || plus_row_descends((h.s_start, h.s_end), plus(hit.subject_frame))
        {
            return Self::of_descending_rows(hit, [None; 2]);
        }
        Self::of_hit(h, hit.seqalign_num_ident)
    }

    /// The values of the HSP of `hit` with a row of a plus frame whose start lies above its end
    /// ([`Self::of_row_ranges`]): `seqalign::row_seq_range` of each row, the least and greatest
    /// nucleotide of its Std-seg's intervals where a translated row runs from its high end; or
    /// with the ranges that `given` gives in place of the row's ([`Self::of_rows`]).
    #[cold]
    #[inline(never)]
    fn of_descending_rows(hit: &PairwiseHit, given: GivenRowRanges) -> Self {
        use crate::report::serial::seqalign::{row_residues, row_seq_range, AlignRow};
        let h = &hit.hit;
        let ops = h.gap_info.as_deref().unwrap_or(&[]);
        // A plus frame is a translated row's or a protein row's (blastp's rows carry frame 1):
        // only a translated row runs from its high end, as no protein row does
        // (`blast_formatter::pairwise`'s `HspCore::check_edit_script` refuses one).
        let range = |ends: (usize, usize), frame: Option<i8>, row: AlignRow| {
            row_seq_range(ends, frame.is_some_and(|f| f > 0), row_residues(ops, row))
        };
        let [query, subject] = given;
        Self::of_values(
            h.bit_score,
            h.e_value,
            hit.seqalign_num_ident,
            h.length,
            query.unwrap_or_else(|| range((h.q_start, h.q_end), hit.query_frame, AlignRow::Query)),
            subject.unwrap_or_else(|| {
                range((h.s_start, h.s_end), hit.subject_frame, AlignRow::Subject)
            }),
        )
    }

    // NCBI reference (598d8ae6): c++/include/objects/seqalign/Dense_diag.hpp:98-121
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:162-169, 252-288
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1458
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
    /// The values of an HSP that NCBI stores as one Dense-diag (an ungapped BLASTP or BLASTN
    /// search's, `seqalign::writes_dense_diags`) of `len` letters from the 0-based `starts` of its
    /// rows (query, subject), the query's as NCBI's `TSeqPos` (a start below 0 of a BLASTN `-db`
    /// HSP is 2^32 less it): the range of each row is `seqalign_read::dense_diag_range`'s, or the
    /// empty `CRange` (`EMPTY_RANGE`) of a Dense-diag of length 0 or of a query row that wraps
    /// past 2^32 - 1. That one sorts at -2 (`GetSeqStop`, 2^32 - 2, as NCBI's `int`) and adds no
    /// letter to the query cover. A gapped BLASTN `-db` HSP whose query start is below 0 is read
    /// here too: NCBI throws where it reads that row's range, so nothing reads these.
    pub(crate) fn of_dense_diag(
        bits: f64,
        e_value: f64,
        seqalign_num_ident: i64,
        length: usize,
        starts: [u64; 2],
        len: u64,
    ) -> Self {
        use crate::report::serial::seqalign::AlignRow;
        use crate::report::serial::seqalign_read::{dense_diag_range, EMPTY_RANGE};
        let range = |row: AlignRow, start| dense_diag_range(row, start, len).unwrap_or(EMPTY_RANGE);
        Self::of_ranges(
            bits,
            e_value,
            seqalign_num_ident,
            length,
            range(AlignRow::Query, starts[0]),
            range(AlignRow::Subject, starts[1]),
        )
    }

    /// [`Self::of_hit`] of an HSP whose Seq-align is a Dense-diag ([`Self::of_dense_diag`]): it
    /// starts at the lower end of each row and is as long as the HSP, which has no gaps.
    pub(crate) fn of_dense_diag_hit(h: &crate::common::Hit, seqalign_num_ident: i64) -> Self {
        Self::of_dense_diag(
            h.bit_score,
            h.e_value,
            seqalign_num_ident,
            h.length,
            [
                row_start((h.q_start, h.q_end)),
                row_start((h.s_start, h.s_end)),
            ],
            h.length as u64,
        )
    }

    /// The values of the HSP `h` of a report's hit list whose Seq-align carries the identities
    /// `seqalign_num_ident` (`PairwiseHit::seqalign_num_ident`): [`Self::of`] of the report's row
    /// of it, which the models of the reads read before the rows are made
    /// (`x_pairwise_par::QueryGroup::read_order`). A search's hit has no row that runs from its
    /// high end (`seqalign::row_seq_range`): its ends are its rows' ranges, unless its Seq-align
    /// is a Dense-diag ([`Self::of_dense_diag_hit`]).
    pub(crate) fn of_hit(h: &crate::common::Hit, seqalign_num_ident: i64) -> Self {
        Self::of_values(
            h.bit_score,
            h.e_value,
            seqalign_num_ident,
            h.length,
            (h.q_start, h.q_end),
            (h.s_start, h.s_end),
        )
    }

    // NCBI reference (598d8ae6): c++/include/util/range.hpp:142-166
    // NCBI reference (598d8ae6): c++/include/util/range.hpp:398-401
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2981
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1458
    /// The values of an HSP of the report whose row has the bit score `bits`, the E-value
    /// `e_value`, the Seq-align identities `seqalign_num_ident`, `length` columns and the 1-based
    /// coordinates `query` and `subject` (start, end) as the row's `Hit` holds them
    /// ([`Self::of_hit`]), or the rows' ranges ([`Self::of`]): `GetSeqStart` and `GetSeqStop`
    /// plus 1 as `TSeqPos` wraps them (a row of length 0 at 0 stops at 2^32 - 1, which plus 1 is
    /// 2^32 in 64 bits and 0 in 32; an archive's all-empty Dense-diag row is the empty `CRange` from
    /// 2^32 - 1 to 2^32 - 2). Each end less 1, wrapping, is the 0-based end, the query's NCBI's
    /// `TSeqPos` (`AlignRow::seq_pos`), the same on 64-bit and on 32-bit (wasm32) targets. The
    /// query cover reads their `CRange<TSeqPos>` after `GetMasterCoverage`'s swap where its
    /// `From` lies above its `To`: from the lesser end up to the greater plus 1, which wraps to 0
    /// at 2^32 - 1 (a row of length 0 at 0 and the empty range are then empty, of length 0; a row
    /// of length 0 at q > 0 covers q - 1 and q: a Dense-seg's, not a Dense-diag's, which
    /// [`Self::of_dense_diag`] reads). The HSP sorts read the lesser end, the query's as
    /// NCBI's `int` (`AlignRow::signed_pos`: the empty range's 2^32 - 2 is -2), the subject's at
    /// its value but in the empty range, -2 there too (`subject_sort_start`).
    pub(crate) fn of_values(
        bits: f64,
        e_value: f64,
        seqalign_num_ident: i64,
        length: usize,
        query: (usize, usize),
        subject: (usize, usize),
    ) -> Self {
        use crate::report::serial::seqalign::AlignRow;
        let zero_based = |position: usize| (position as u64).wrapping_sub(1);
        let query_pos = |position: usize| AlignRow::Query.seq_pos(zero_based(position));
        Self::of_ranges(
            bits,
            e_value,
            seqalign_num_ident,
            length,
            (query_pos(query.0), query_pos(query.1)),
            (zero_based(subject.0), zero_based(subject.1)),
        )
    }

    /// The values of an HSP ([`Self::of_values`], [`Self::of_dense_diag`]) whose rows' 0-based
    /// `GetSeqStart` and `GetSeqStop` are `query` (NCBI's `TSeqPos`) and `subject`.
    fn of_ranges(
        bits: f64,
        e_value: f64,
        seqalign_num_ident: i64,
        length: usize,
        query: (u64, u64),
        subject: (u64, u64),
    ) -> Self {
        use crate::report::serial::seqalign::AlignRow;
        let (query_from, query_to_open) = master_range(query);
        Self {
            bits,
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1185-1190
            // The comparators read the Seq-align's E-value (`GetAlnScores`), 0 below 1e-180:
            // two HSPs below it tie; -1 where the Seq-align has none.
            evalue: crate::report::serial::seqalign::seqalign_evalue_read(e_value),
            num_ident: seqalign_num_ident,
            length: length as i64,
            query_from,
            query_to_open,
            query_sort_start: AlignRow::Query.signed_pos(query_from as i64),
            subject_sort_start: subject_sort_start(subject),
            unconverted: false,
            untranslated: false,
            unread_rows: [false; 2],
            unread_table: false,
            unread_scores: false,
            seq_evalue: -1.0,
            seq_percent_identity: -1.0,
        }
    }

    /// These values with the `seq_evalue` and `seq_percent_identity` `seq` of the HSP's Seq-align
    /// (`None`: it has neither, -1 as here).
    pub(crate) fn with_seq_scores(self, seq: Option<[f64; 2]>) -> Self {
        match seq {
            Some([seq_evalue, seq_percent_identity]) => Self {
                seq_evalue,
                seq_percent_identity,
                ..self
            },
            None => self,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
    /// `GetAlignmentLength` of `aln` and `translation`: the HSP's columns, except TBLASTX's
    /// (`tblastx`), whose Std-seg of two nucleotide rows becomes a Dense-seg of nucleotide lengths,
    /// three per amino acid, unless `translation` (`CreateTranslatedDensegFromNADenseg`, the
    /// lengths in amino acids); an `untranslated` HSP's `length` is its Dense-seg's columns.
    pub(crate) fn alignment_length(&self, tblastx: bool, translation: bool) -> i64 {
        if tblastx && !translation && !self.untranslated {
            3 * self.length
        } else {
            self.length
        }
    }
}

/// The 0-based start of a Dense-diag's row whose 1-based ends are `ends`: the lower one less 1
/// (of a length-0 row, whose range is empty at any start, not its start).
pub(crate) fn row_start(ends: (usize, usize)) -> u64 {
    (ends.0.min(ends.1) as u64).wrapping_sub(1)
}

/// `list.sort(less)` of a C++ `std::list` holding the elements of `list` (NCBI's sorts of hits and
/// HSPs): `less` is called with the same elements, in the same argument order and in the same
/// sequence as the list sort of the C++ library that NCBI's BLAST+ 2.17.0 is built with (GCC 13),
/// and the elements end in the order that the answers give. The steps were written from what
/// g++ 13's `std::list::sort` did with comparators that recorded each call and answered from a
/// script or at random (every answer sequence for lists of up to 9 elements, and random answers
/// for lists of up to 20,000 elements); the fixture of the test `list_sort_calls_as_observed`
/// (`tests/unit/list_sort_observed`) keeps a part of those records.
///
/// A list of fewer than two elements is left as it is, without a call. Otherwise the sort reads
/// the elements from the front, one at a time, and keeps those read as runs: stretches of
/// consecutive elements, merged in order, whose lengths are distinct powers of two, the longer
/// runs nearer the front. Each element read is a new run of one at the back; then, while the run
/// before the last one has the same length as the last one, the two are merged into one. When all
/// the elements are read, the runs are merged from the back: the last run with the one before it,
/// then that run with the one before it, up to the first run.
///
/// Two neighbouring runs are merged by taking their elements from the front: while both have
/// elements left, `less(later, earlier)` is asked with the first element left of the run behind
/// (`later`) and the first one left of the run in front (`earlier`); the answer true takes the
/// element of the run behind, false the one of the run in front. When one run is used up, the rest
/// of the other follows without a call. With a strict weak order `less` this is a stable sort
/// (elements that compare equal keep their order); with any other comparator the order is still
/// the one that the same answers give in NCBI's sort.
fn list_sort(list: &mut [usize], mut less: impl FnMut(&usize, &usize) -> bool) {
    let len = list.len();
    if len < 2 {
        return;
    }
    let mut front_run = Vec::with_capacity(len);
    for read in 1..=len {
        // The runs are the binary digits of `read - 1` before this element is read.
        let mut size = 1;
        while (read - 1) & size != 0 {
            merge_runs(
                list,
                read - 2 * size,
                read - size,
                read,
                &mut front_run,
                &mut less,
            );
            size *= 2;
        }
    }
    // The runs in front of `start` have the lengths of the binary digits of `start`, the shortest
    // last; the merged back part runs from `start` to the end.
    let mut start = len;
    while start != 0 {
        let size = start & start.wrapping_neg();
        merge_runs(list, start - size, start, len, &mut front_run, &mut less);
        start -= size;
    }
}

/// Merges the run `list[start..middle]` with the run `list[middle..end]` behind it, as
/// `list_sort` describes; `front_run` is scratch space for the run in front.
fn merge_runs(
    list: &mut [usize],
    start: usize,
    middle: usize,
    end: usize,
    front_run: &mut Vec<usize>,
    less: &mut impl FnMut(&usize, &usize) -> bool,
) {
    if start == middle || middle == end {
        return;
    }
    front_run.clear();
    front_run.extend_from_slice(&list[start..middle]);
    let (mut front, mut behind, mut next) = (0, middle, start);
    while front < front_run.len() && behind < end {
        if less(&list[behind], &front_run[front]) {
            list[next] = list[behind];
            behind += 1;
        } else {
            list[next] = front_run[front];
            front += 1;
        }
        next += 1;
    }
    // The rest of the run behind is in place already; the rest of the run in front fills the gap.
    let rest = &front_run[front..];
    list[next..next + rest.len()].copy_from_slice(rest);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1382-1400
/// `SortHspByScoreDescending`.
pub(crate) fn hsp_by_score_descending(info1: &HspScores, info2: &HspScores) -> bool {
    info1.bits > info2.bits
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1403-1431
/// `SortHspByMasterStartAscending`.
pub(crate) fn hsp_by_query_start_ascending(info1: &HspScores, info2: &HspScores) -> bool {
    if info1.query_sort_start == info2.query_sort_start {
        info1.evalue < info2.evalue
    } else {
        info1.query_sort_start < info2.query_sort_start
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1433-1458
/// `SortHspBySubjectStartAscending`.
pub(crate) fn hsp_by_subject_start_ascending(info1: &HspScores, info2: &HspScores) -> bool {
    if info1.subject_sort_start == info2.subject_sort_start {
        info1.evalue < info2.evalue
    } else {
        info1.subject_sort_start < info2.subject_sort_start
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1432-1458
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:153-168,252-288
// NCBI reference (598d8ae6): c++/include/util/range.hpp:290-300,345-357
/// The start that `SortHspBySubjectStartAscending` reads of a subject row whose 0-based ends
/// (`GetSeqStart`, `GetSeqStop`) are `ends`: the lesser as NCBI's `int` where the row is the empty
/// `CRange<TSeqPos>` of an all-empty Dense-diag Seq-align (From 2^32 - 1, To 2^32 - 2,
/// `seqalign_read`'s `EMPTY_RANGE`; on a 32-bit target its 1-based From wraps to 0, 0-based
/// 2^64 - 1), whose 2^32 - 2 is -2, before every other start; else the lesser at its value, a long
/// subject's position past NCBI's 32-bit types too (approved exception 40,
/// `PD-LOSAT-NCBI-DEFECTS.d/1884.md`: where NCBI's `int` would read it below 0, LOSAT keeps the
/// sequence's order), a minus-strand row's too, which a `Hit` holds from its high end. Only those
/// two forms of the empty range read -2: the ends of a minus-strand row of 2 letters at exactly
/// 2^32 - 2 and 2^32 - 1 (a subject of at least 2^32 letters, in an archive only) are the same
/// two numbers, so that row sorts at -2 too, NCBI's `int` of its start, not at its value.
fn subject_sort_start((start, stop): (u64, u64)) -> i64 {
    use crate::report::serial::seqalign_read::EMPTY_RANGE;
    const EMPTY_FROM: u64 = EMPTY_RANGE.0;
    const EMPTY_TO: u64 = EMPTY_RANGE.1;
    match (start, stop) {
        (EMPTY_FROM | u64::MAX, EMPTY_TO) => -2,
        _ => start.min(stop) as i64,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1296
/// `SortHspByPercentIdentityDescending` with NCBI's `kTranslation` (`translation`; the lengths
/// of `HspScores::alignment_length`).
pub(crate) fn hsp_by_percent_identity_descending(
    info1: &HspScores,
    info2: &HspScores,
    tblastx: bool,
    translation: bool,
) -> bool {
    let length1 = info1.alignment_length(tblastx, translation);
    let length2 = info2.alignment_length(tblastx, translation);
    if length1 > 0 && length2 > 0 && info1.num_ident > 0 && info2.num_ident > 0 {
        let ratio1 = info1.num_ident as f64 / length1 as f64;
        let ratio2 = info2.num_ident as f64 / length2 as f64;
        if ratio1 == ratio2 {
            info1.evalue < info2.evalue
        } else {
            ratio1 >= ratio2
        }
    } else {
        info1.evalue < info2.evalue
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3163-3171
/// `GetPercentIdentity` of `numerator` and `denominator`.
pub(crate) fn percent_identity(numerator: i64, denominator: i64) -> f64 {
    if numerator == denominator {
        100.0
    } else {
        100.0 * numerator as f64 / denominator as f64
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4317-4356
/// `GetSeqAlignSetCalcPercentIdent` of the HSPs `order` of `hsps`.
fn set_percent_identity(
    hsps: &[HspScores],
    order: &[usize],
    tblastx: bool,
    translation: bool,
) -> f64 {
    if order.is_empty() {
        return -1.0;
    }
    let (mut highest_bits, mut highest_length, mut highest_ident) = (0.0, 1, 0);
    for &k in order {
        let hsp = &hsps[k];
        if hsp.bits > highest_bits {
            highest_length = hsp.alignment_length(tblastx, translation);
            highest_ident = hsp.num_ident;
            highest_bits = hsp.bits;
        }
    }
    percent_identity(highest_ident, highest_length)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2969-2992
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2940-2966
// NCBI reference (598d8ae6): c++/include/util/range.hpp:312-334
// NCBI reference (598d8ae6): c++/include/util/range.hpp:358-371
/// `GetMasterCoverage` (and the `master_covered_length` of `GetSeqAlignCoverageParams`, which
/// merges the same ranges, align_format_util.cpp:2997-3010) of the HSPs `hsps` in their order:
/// their query ranges (`HspScores::query_from`, `HspScores::query_to_open`) in a stable sort by
/// their `From`, each merged into the one before it where the two intersect (`IntersectingWith`,
/// which an empty range never does, `CombinationWith`) by `s_MergeRangeList`, and the lengths of
/// the merged ranges summed. Of ranges that are not empty that is the number of query positions
/// in their union, in any order; an empty one (a row of length 0 at 0: From 0, ToOpen 0) splits
/// the merge of the ranges on either side of it in that sort, so that their common positions
/// count twice. NCBI sums the lengths in an `int`; the sum here is a `u64` (larger than any
/// query).
pub(crate) fn query_coverage<'a>(hsps: impl IntoIterator<Item = &'a HspScores>) -> u64 {
    let mut ranges: Vec<(u64, u64)> = hsps
        .into_iter()
        .map(|hsp| (hsp.query_from, hsp.query_to_open))
        .collect();
    master_covered_length(&mut ranges)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2973-2978
// NCBI reference (598d8ae6): c++/include/util/range.hpp:142-166
/// The query's `CRange<TSeqPos>` that `GetMasterCoverage` reads of a Seq-align whose query row's
/// 0-based ends (`GetSeqRange(0)`'s `GetFrom` and `GetTo`, NCBI's `TSeqPos`) are `ends`, after its
/// swap of a range whose `From` lies above its `To`: (`From`, `ToOpen`), from the lesser end up to
/// the greater plus 1, which wraps to 0 at 2^32 - 1 (the empty range, From 2^32 - 1 and To
/// 2^32 - 2, becomes From 2^32 - 2, ToOpen 0, of length 0). The one owner of that range for the
/// pairwise query cover (`HspScores::of_ranges`) and every
/// tabular `qcovs`: `blast_formatter`'s (`tabular_seqalign`'s `master_coverage`) and the search
/// programs' (`report::tabular::subject_covered_length`).
pub(crate) fn master_range((start, stop): (u64, u64)) -> (u64, u64) {
    use crate::report::serial::seqalign::AlignRow;
    (
        start.min(stop),
        AlignRow::Query.seq_pos(start.max(stop) + 1),
    )
}

/// The sum of the lengths of the query ranges `ranges` ((`From`, `ToOpen`), `master_range`, in the
/// Seq-aligns' order) after `GetMasterCoverage`'s stable sort by their `From` (in place) and
/// `s_MergeRangeList` (`query_coverage`): the one merge of the pairwise query cover and every
/// tabular `qcovs` (`master_range`).
pub(crate) fn master_covered_length(ranges: &mut [(u64, u64)]) -> u64 {
    ranges.sort_by_key(|&(from, _)| from);
    let length = |(from, to_open): (u64, u64)| to_open.saturating_sub(from);
    let mut covered = 0u64;
    let mut merged: Option<(u64, u64)> = None;
    for &(from, to_open) in ranges.iter() {
        merged = match merged {
            Some((first, end)) if from.max(first) < to_open.min(end) => {
                Some((first.min(from), end.max(to_open)))
            }
            Some(previous) => {
                covered += length(previous);
                Some((from, to_open))
            }
            None => Some((from, to_open)),
        };
    }
    covered + merged.map_or(0, length)
}

/// The order of one query's hits after `sort_query_hits`: the hits (indices of the input) in
/// their new order, and each hit's HSPs (indices of that hit's HSPs, by input hit).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SortedHits {
    pub(crate) hits: Vec<usize>,
    pub(crate) hsps: Vec<Vec<usize>>,
    /// The first HSP (its hit, its index among the hit's HSPs) of which a comparator read what
    /// NCBI cannot read: `GetAlignmentLength` while the HSP is unconverted
    /// (`HspScores::unconverted`) or `GetSeqRange` of a row that does not read
    /// (`HspScores::unread_rows`), or `GetAlnScores` of one whose scores do not read
    /// (`HspScores::unread_scores`), with what it read. NCBI's sort throws that read's error there,
    /// so the order is then never used.
    pub(crate) unconverted_read: Option<(usize, usize, FailedRead)>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3102-3118
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3065-3100
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1249-1257
/// `SortSeqalignForSortableFormat` of `aln_set` with `tblastx`, `hit_sort` and `hsp_sort`, for one
/// query whose hits (`HspListToHitList`: one per subject, as the report groups them) are `hits`,
/// each with its HSPs in the report's order; `None` when `sort` sorts nothing (no work, the order
/// stays).
///
/// NCBI's `kTranslation` is a static that only the hit sort by percent identity sets, to
/// whether `m_Program` is "tblastx", before it sorts each query's hits; it is zero-initialised, so
/// it is true for the whole run exactly when the program is `tblastx` and `-sorthits 3` is given,
/// and the HSP sort by percent identity reads it too.
pub(crate) fn sort_query_hits(
    sort: ReportSort,
    tblastx: bool,
    hits: &[Vec<HspScores>],
) -> Option<SortedHits> {
    if !sort.sorts() {
        return None;
    }
    let translation = tblastx && sort.hits == Some(3);
    let read = Cell::new(None);
    let mut orders: Vec<Vec<usize>> = hits.iter().map(|hsps| (0..hsps.len()).collect()).collect();
    let mut order: Vec<usize> = (0..hits.len()).collect();
    match sort.hits {
        Some(2) => list_sort(&mut order, |&a, &b| {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1597-1622
            // `GetAlnScores` of each of `a`'s HSPs, then of `b`'s, in their order.
            for hit in [a, b] {
                for &k in &orders[hit] {
                    read_scores(&read, hits, (hit, k));
                }
            }
            total_score(&hits[a], &orders[a]) >= total_score(&hits[b], &orders[b])
        }),
        Some(1) => list_sort(&mut order, |&a, &b| {
            hit_by_score_descending(hits, &mut orders, a, b, &read)
        }),
        Some(3) => list_sort(&mut order, |&a, &b| {
            hit_by_percent_identity_descending(
                hits,
                &mut orders,
                (a, b),
                &read,
                tblastx,
                translation,
            )
        }),
        Some(4) => {
            let has_unread_query = hits
                .iter()
                .any(|hsps| hsps.iter().any(|hsp| hsp.unread_rows[0]));
            list_sort(&mut order, |&a, &b| {
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
                // `GetMasterCoverage` of `a`'s HSPs, then of `b`'s, reads their query ranges.
                if has_unread_query {
                    for hit in [a, b] {
                        for k in 0..hits[hit].len() {
                            read_range(&read, hits, (hit, k), 0);
                        }
                    }
                }
                hit_by_query_coverage_descending(hits, &orders, a, b, &read)
            });
        }
        _ => {}
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3085-3097
    // The HSPs of each hit are sorted in the sorted order of the hits.
    for &hit in &order {
        let (hsps, hsp_order) = (&hits[hit], &mut orders[hit]);
        match sort.hsps {
            Some(2) => list_sort(hsp_order, |&x, &y| {
                read_range(&read, hits, (hit, x), 0);
                read_range(&read, hits, (hit, y), 0);
                // The E-values of equal starts (`GetAlnScores`).
                if hsps[x].query_sort_start == hsps[y].query_sort_start {
                    read_scores(&read, hits, (hit, x));
                    read_scores(&read, hits, (hit, y));
                }
                hsp_by_query_start_ascending(&hsps[x], &hsps[y])
            }),
            Some(3) => list_sort(hsp_order, |&x, &y| {
                read_percent_identity(&read, hits, (hit, [x, y]), translation);
                hsp_by_percent_identity_descending(&hsps[x], &hsps[y], tblastx, translation)
            }),
            Some(1) => list_sort(hsp_order, |&x, &y| {
                read_scores(&read, hits, (hit, x));
                read_scores(&read, hits, (hit, y));
                hsp_by_score_descending(&hsps[x], &hsps[y])
            }),
            Some(4) => list_sort(hsp_order, |&x, &y| {
                read_range(&read, hits, (hit, x), 1);
                read_range(&read, hits, (hit, y), 1);
                if hsps[x].subject_sort_start == hsps[y].subject_sort_start {
                    read_scores(&read, hits, (hit, x));
                    read_scores(&read, hits, (hit, y));
                }
                hsp_by_subject_start_ascending(&hsps[x], &hsps[y])
            }),
            _ => {}
        }
    }
    Some(SortedHits {
        hits: order,
        hsps: orders,
        unconverted_read: read.get(),
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1272
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4334-4336
/// Notes that a comparator reads `GetAlignmentLength` of HSP `k` of hit `hit` (the percent
/// identity sorts: `SortHspByPercentIdentityDescending` reads `info1`'s, then `info2`'s;
/// `GetSeqAlignSetCalcPercentIdent` every HSP's, in the hit's order): `read` keeps the first read
/// of an unconverted HSP (`SortedHits::unconverted_read`); an `untranslated` one throws only
/// with NCBI's `kTranslation` (`translation`).
fn read_length(
    read: &Cell<Option<(usize, usize, FailedRead)>>,
    hits: &[Vec<HspScores>],
    (hit, k): (usize, usize),
    translation: bool,
) {
    let hsp = &hits[hit][k];
    if hsp.unconverted && (translation || !hsp.untranslated) && read.get().is_none() {
        read.set(Some((hit, k, FailedRead::Length)));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1403-1458
/// Notes that a comparator reads `GetSeqRange` of `row` of HSP `k` of hit `hit` (the sorts by
/// query coverage, query start and subject start): `read` keeps the first read of a row that
/// does not read (`HspScores::unread_rows`, `SortedHits::unconverted_read`).
fn read_range(
    read: &Cell<Option<(usize, usize, FailedRead)>>,
    hits: &[Vec<HspScores>],
    (hit, k): (usize, usize),
    row: usize,
) {
    if read.get().is_none() && hits[hit][k].unread_rows[row] {
        read.set(Some((hit, k, FailedRead::Range(row))));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
/// Notes that a comparator reads `GetAlnScores` of HSP `k` of hit `hit`: `read` keeps the first
/// read of an HSP whose scores do not read (`HspScores::unread_scores`,
/// `SortedHits::unconverted_read`).
fn read_scores(
    read: &Cell<Option<(usize, usize, FailedRead)>>,
    hits: &[Vec<HspScores>],
    (hit, k): (usize, usize),
) {
    // The HSP's flag first: most HSPs read, and the comparators note each read.
    if hits[hit][k].unread_scores && read.get().is_none() {
        read.set(Some((hit, k, FailedRead::AlnScores)));
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1261-1272
/// The reads of `SortHspByPercentIdentityDescending` of HSPs `x` and `y` of hit `hit`:
/// `GetAlnScores` of `x`, of `y`, then `GetAlignmentLength` of `x`, of `y`.
fn read_percent_identity(
    read: &Cell<Option<(usize, usize, FailedRead)>>,
    hits: &[Vec<HspScores>],
    (hit, [x, y]): (usize, [usize; 2]),
    translation: bool,
) {
    read_scores(read, hits, (hit, x));
    read_scores(read, hits, (hit, y));
    read_length(read, hits, (hit, x), translation);
    read_length(read, hits, (hit, y), translation);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1597-1622
/// The sum of the bit scores of the HSPs `order` of `hsps`, added in that order from 0
/// (`SortHitByTotalScoreDescending` compares two with `>=`).
pub(crate) fn total_score(hsps: &[HspScores], order: &[usize]) -> f64 {
    order.iter().fold(0.0, |total, &k| total + hsps[k].bits)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1297-1317
/// `SortHitByScoreDescending` of hits `a` and `b`: sorts both hits' HSPs by score (kept: the
/// order of their HSPs afterwards), then compares their first HSPs' bit scores.
fn hit_by_score_descending(
    hits: &[Vec<HspScores>],
    orders: &mut [Vec<usize>],
    a: usize,
    b: usize,
    read: &Cell<Option<(usize, usize, FailedRead)>>,
) -> bool {
    for hit in [a, b] {
        let hsps = &hits[hit];
        list_sort(&mut orders[hit], |&x, &y| {
            read_scores(read, hits, (hit, x));
            read_scores(read, hits, (hit, y));
            hsp_by_score_descending(&hsps[x], &hsps[y])
        });
    }
    read_scores(read, hits, (a, orders[a][0]));
    read_scores(read, hits, (b, orders[b][0]));
    hits[a][orders[a][0]].bits > hits[b][orders[b][0]].bits
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1595
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4473-4488
/// `SortHitByPercentIdentityDescendingEx` of hits `a` and `b`: the `seq_evalue` and
/// `seq_percent_identity` of each one's first HSP as they are (`HspScores::seq_evalue`; -1 where
/// it has none, as every search's Seq-align; one that does not read, `HspScores::unread_table`,
/// is the sort's error); where either percentage is below 0, the comparison sorts both hits'
/// HSPs by percent identity (kept) and takes their `GetSeqAlignSetCalcPercentIdent`. Equal
/// percentages, or one not above 0, compare the E-values (`-1 < -1`, false).
fn hit_by_percent_identity_descending(
    hits: &[Vec<HspScores>],
    orders: &mut [Vec<usize>],
    (a, b): (usize, usize),
    read: &Cell<Option<(usize, usize, FailedRead)>>,
    tblastx: bool,
    translation: bool,
) -> bool {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1573-1578
    // `GetSeqAlignSetCalcParamsFromASN` of `a`'s, then `b`'s, first HSP reads its `seq_` scores:
    // their `seq_evalue` and `seq_percent_identity`, -1 where it has none.
    for hit in [a, b] {
        let k = orders[hit][0];
        if read.get().is_none() && hits[hit][k].unread_table {
            read.set(Some((hit, k, FailedRead::Scores)));
        }
    }
    let first = |hit: usize| &hits[hit][orders[hit][0]];
    let (evalue1, evalue2) = (first(a).seq_evalue, first(b).seq_evalue);
    let (mut percent1, mut percent2) =
        (first(a).seq_percent_identity, first(b).seq_percent_identity);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1543-1559
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1581-1582
    // Only where either is below 0 (`s_CalcAlnPercentIdent`): both hits' HSPs are sorted by
    // percent identity and each hit's identity computed from them.
    if percent1 < 0.0 || percent2 < 0.0 {
        for hit in [a, b] {
            let hsps = &hits[hit];
            list_sort(&mut orders[hit], |&x, &y| {
                read_percent_identity(read, hits, (hit, [x, y]), translation);
                hsp_by_percent_identity_descending(&hsps[x], &hsps[y], tblastx, translation)
            });
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4330-4340
        // `GetSeqAlignSetCalcPercentIdent` of each HSP: its length, then its scores.
        for hit in [a, b] {
            for &k in &orders[hit] {
                read_length(read, hits, (hit, k), translation);
                read_scores(read, hits, (hit, k));
            }
        }
        percent1 = set_percent_identity(&hits[a], &orders[a], tblastx, translation);
        percent2 = set_percent_identity(&hits[b], &orders[b], tblastx, translation);
    }
    if percent1 > 0.0 && percent2 > 0.0 {
        if percent1 == percent2 {
            evalue1 < evalue2
        } else {
            percent1 >= percent2
        }
    } else {
        evalue1 < evalue2
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1318-1344
/// `SortHitByMasterCoverageDescending` of hits `a` and `b` (the query cover of each hit's HSPs
/// in their current order, then their first HSPs).
fn hit_by_query_coverage_descending(
    hits: &[Vec<HspScores>],
    orders: &[Vec<usize>],
    a: usize,
    b: usize,
    read: &Cell<Option<(usize, usize, FailedRead)>>,
) -> bool {
    let in_order = move |hit: usize| orders[hit].iter().map(move |&k| &hits[hit][k]);
    let cov1 = query_coverage(in_order(a));
    let cov2 = query_coverage(in_order(b));
    if cov1 > cov2 {
        true
    } else if cov1 == cov2 {
        read_scores(read, hits, (a, orders[a][0]));
        read_scores(read, hits, (b, orders[b][0]));
        hits[a][orders[a][0]].evalue < hits[b][orders[b][0]].evalue
    } else {
        false
    }
}

#[cfg(test)]
#[path = "hit_sort_tests.rs"]
mod hit_sort_tests;
