//! The Seq-aligns of a BLAST archive as NCBI's tabular formats read them (`-outfmt 6`, 7, 10 and
//! 20 of blast_formatter, `report::tabular_seqalign`): the split of an ungapped search's
//! Seq-aligns (`PrepareBlastUngappedSeqalign`), the scores (`GetAlnScores`, `GetNamedScore`), each
//! row's Seq-id and range (`GetSeqRange`, a Std-seg's its own), and the Dense-seg of two rows
//! that the formatter builds (`CreateDensegFromDendiag`, `CreateDensegFromStdseg` and for two
//! nucleotide rows `CreateTranslatedDensegFromNADenseg`, or the Dense-seg as it is). The mirror of
//! `seqalign`, which writes them; the one reader of the archive path (line RG item F3).
//!
//! What NCBI reads of a form that BLAST's archives do not hold (a Dense-seg of other than two
//! rows, vectors of other sizes than its segments', a Dense-seg's or Dense-diags' row without
//! letters, a Std-seg location that is neither an interval nor empty, a Std-seg of more rows than
//! the first) reads memory the archive does not decide or is not modelled: it is LOSAT's refusal
//! by name ([`ReadStop::Unsupported`]). NCBI's own exceptions of the conversions and ranges are
//! [`Stop::Exception`]s with NCBI's texts, a Std-seg's row without letters among them where a
//! report reads it (`ReadAlign::converted_dense_seg`, `PairDenseg::rows_with_letters`).

use std::borrow::Cow;

use crate::core::subject_pos::{
    int4_cells, AlignRow, StoredStarts, SubjectPos, WidePositions, NARROW_ESCAPE, NARROW_NONE,
};
use crate::report::archive::read::{invalid_row, seq_align_id, std_seg_row_id, Stop};
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::{IntList, V};
use crate::report::serial::asn_types::{Value, M};
use crate::report::serial::seqalign::{
    row_range_exception, seq_align_exception, RowRangeError, Strand,
};
use crate::report::use_this_seq::{converts, gi_of_name};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::ParsedSeqId;

/// Where reading a Seq-align stops.
#[derive(Debug)]
pub(crate) enum ReadStop {
    /// Where NCBI's code stops (`report::archive::read::Stop`).
    Stop(Stop),
    /// A form that LOSAT does not read as NCBI: what it is.
    Unsupported(&'static str),
}

impl From<Stop> for ReadStop {
    fn from(stop: Stop) -> Self {
        ReadStop::Stop(stop)
    }
}

/// The `Seq-align.segs` CHOICE variant (`table::member::seq_align::segs`), stored in one byte so
/// `ReadAlign` stays 32 bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
enum SegsVariant {
    Dendiag = 0,
    Denseg = 1,
    Std = 2,
    Packed = 3,
    Disc = 4,
    Spliced = 5,
    Sparse = 6,
}

const _: () = {
    use member::seq_align::{segs, SEGS};
    assert!(segs::DENDIAG.of == SEGS.ty && segs::DENDIAG.at == SegsVariant::Dendiag as u16);
    assert!(segs::DENSEG.of == SEGS.ty && segs::DENSEG.at == SegsVariant::Denseg as u16);
    assert!(segs::STD.of == SEGS.ty && segs::STD.at == SegsVariant::Std as u16);
    assert!(segs::PACKED.of == SEGS.ty && segs::PACKED.at == SegsVariant::Packed as u16);
    assert!(segs::DISC.of == SEGS.ty && segs::DISC.at == SegsVariant::Disc as u16);
    assert!(segs::SPLICED.of == SEGS.ty && segs::SPLICED.at == SegsVariant::Spliced as u16);
    assert!(segs::SPARSE.of == SEGS.ty && segs::SPARSE.at == SegsVariant::Sparse as u16);
};

impl SegsVariant {
    #[inline]
    fn from_index(index: u16) -> Self {
        match index {
            0 => Self::Dendiag,
            1 => Self::Denseg,
            2 => Self::Std,
            3 => Self::Packed,
            4 => Self::Disc,
            5 => Self::Spliced,
            6 => Self::Sparse,
            _ => unreachable!("Seq-align.segs CHOICE variant index: {index}"),
        }
    }

    #[inline]
    fn as_str(self) -> &'static str {
        match self {
            Self::Dendiag => "dendiag",
            Self::Denseg => "denseg",
            Self::Std => "std",
            Self::Packed => "packed",
            Self::Disc => "disc",
            Self::Spliced => "spliced",
            Self::Sparse => "sparse",
        }
    }
}

/// One Seq-align of a result set as the formatter reads it: the archive's, or one Dense-diag of
/// an ungapped search's Seq-align that `PrepareBlastUngappedSeqalign` made a Seq-align of its own
/// (`piece`), whose scores are the Dense-diag's (the Dense-diag's `GetScores` set as the Seq-align's scores).
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReadAlign<'a> {
    align: &'a Value,
    segs_value: &'a Value,
    piece: Option<&'a Value>,
    align_ty: u16,
    segs_ty: u16,
    piece_ty: u16,
    segs_variant: SegsVariant,
}

const _: () = assert!(std::mem::size_of::<ReadAlign<'_>>() <= 32);

impl<'a> ReadAlign<'a> {
    #[inline]
    fn new(align: V<'a>, piece: Option<V<'a>>, segs_variant: SegsVariant, segs: V<'a>) -> Self {
        Self {
            align: align.value,
            segs_value: segs.value,
            piece: piece.map(|v| v.value),
            align_ty: align.ty,
            segs_ty: segs.ty,
            piece_ty: piece.map_or(0, |v| v.ty),
            segs_variant,
        }
    }

    /// The archive's Seq-align (for a piece, the one it was cut from).
    #[inline]
    pub(crate) fn align_value(&self) -> V<'a> {
        V::new(self.align_ty, self.align)
    }

    #[inline]
    fn piece_value(&self) -> Option<V<'a>> {
        self.piece.map(|value| V::new(self.piece_ty, value))
    }

    #[inline]
    fn segs_view(&self) -> V<'a> {
        V::new(self.segs_ty, self.segs_value)
    }
}

/// LOSAT's reason where NCBI's conversion of a `gi:` score name throws.
const GI_THROWS: &str =
    "a gi: score whose name NCBI BLAST+ cannot convert to a GI, where it throws";

/// Whose list of a Seq-align [`ReadAlign::use_this_seq`] gives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ListReads {
    /// `GetAlnScores`' (outfmt 0's heading, the organism report).
    Scores,
    /// `GetSeqAlignSetCalcParamsFromASN`'s (the description table's).
    Table,
}

/// What a read of a Seq-align's scores says of its "use this seqid" list
/// ([`ReadAlign::use_this_seq`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Listed {
    /// It has none.
    No,
    /// No score names a GI: the list is that of the `ext`, if any ([`ReadAlign::ext_list`]).
    Ext,
    /// A score names a GI.
    Scores,
}

impl Listed {
    /// Whether the Seq-align may have a list.
    pub(crate) fn may(self) -> bool {
        self != Self::No
    }
}

/// What `GetAlnScores` reads (align_format_util.cpp:811-848): each -1 where the list has none
/// (`comp_adjustment_method` 0).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct AlnScores {
    pub(crate) score: i64,
    pub(crate) bit_score: f64,
    pub(crate) evalue: f64,
    pub(crate) num_ident: i64,
    /// The "sum_n" score: the size of the HSP's linked set (the number in parentheses after
    /// "Expect" in outfmt 0).
    pub(crate) sum_n: i64,
    /// The "comp_adjustment_method" score (outfmt 0's `Method:`; -1 for one past `i32`).
    pub(crate) comp_adjustment_method: i32,
    /// Whether the Seq-align may have a "use this seqid" list, and what tells it.
    pub(crate) listed: Listed,
}
const _: () = assert!(std::mem::size_of::<AlnScores>() == 48);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4470-4525
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
/// The values of `GetSeqAlignSetCalcParamsFromASN` of a subject's run of Seq-aligns: the scores
/// of the list of the run's first Seq-align that `table_scores` reads, as `s_GetBlastScore` reads
/// them (the last of a name), each -1 where the list has none (`hsp_num` 0). Where `hsp_num` is
/// not 0 the description table shows the run's row from these (`x_GetScoreInfoForTable`): bits,
/// E-value, total, query cover, identity and `sum_n` (1 for -1); no search writes `seq_hspnum`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct TableValues {
    pub(crate) hsp_num: i64,
    pub(crate) evalue: f64,
    pub(crate) bit_score: f64,
    pub(crate) total_bit_score: f64,
    pub(crate) percent_coverage: i64,
    pub(crate) percent_identity: f64,
    pub(crate) sum_n: i64,
}

impl Default for TableValues {
    fn default() -> Self {
        Self {
            hsp_num: 0,
            evalue: -1.0,
            bit_score: -1.0,
            total_bit_score: -1.0,
            percent_coverage: -1,
            percent_identity: -1.0,
            sum_n: -1,
        }
    }
}

impl TableValues {
    /// The score of a name of `table_scores`' list into the value it sets, `value` of the kind
    /// its `Get*` reads (checked by the caller); a `seq_percent_identity` of another kind is not
    /// read (`IsInt`, `IsReal`).
    #[inline(always)]
    fn set(&mut self, name: &[u8], value: V<'_>) {
        match (name, value.choice()) {
            (b"seq_evalue", (_, v)) => self.evalue = v.real(),
            (b"seq_bit_score", (_, v)) => self.bit_score = v.real(),
            (b"seq_total_bit_score", (_, v)) => self.total_bit_score = v.real(),
            (b"seq_percent_coverage", (_, v)) => self.percent_coverage = v.int(),
            (b"seq_hspnum", (_, v)) => self.hsp_num = v.int(),
            (b"sum_n", (_, v)) => self.sum_n = v.int(),
            (b"seq_percent_identity", ("int", v)) => self.percent_identity = v.int() as f64,
            (b"seq_percent_identity", ("real", v)) => self.percent_identity = v.real(),
            _ => {}
        }
    }
}

impl AlnScores {
    /// The raw score as the `int` that NCBI reads it into: a value past the `int` range is
    /// refused (NCBI's ASN.1 read of `Score.value.int` fails on it before any format).
    pub(crate) fn int_score(&self) -> Result<i32, ReadStop> {
        i32::try_from(self.score).map_err(|_| ReadStop::Unsupported("a score past the int range"))
    }

    /// The identities count as the `int` that NCBI reads it into (-1 where the list has none),
    /// refused past the `int` range as `int_score`.
    pub(crate) fn int_num_ident(&self) -> Result<i32, ReadStop> {
        i32::try_from(self.num_ident)
            .map_err(|_| ReadStop::Unsupported("a num_ident past the int range"))
    }
}

/// The Dense-seg of two rows that the tabular formats build of a Seq-align
/// (tabular.cpp:925-941): its segments' starts (two per segment, -1 for a gap) and lengths (in
/// the rows' residues where it has widths), the strands of its first segment (`GetSeqStrand`:
/// plus where the Dense-seg has none; `CDense_seg::Reverse`, Dense_seg.cpp:644-681, flips the
/// strands vector in place without reversing segment order, so the reversed Dense-seg's
/// first-segment strands are the flipped `strands`) and the rows' widths. The starts and the
/// lengths are read through [`PairDenseg::start`], [`PairDenseg::starts`] and
/// [`PairDenseg::lens`].
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct PairDenseg {
    /// The starts, cell `2 * segment + row` (NCBI's -1 for a gap), each in 4 bytes as dev's
    /// `i32` starts by the one owner [`subject_pos::narrow`](crate::core::subject_pos::narrow)
    /// (a start of 2^32 - 2 or more in `wide`), then the lengths, one per segment: one block of
    /// 4 bytes a start and a length (a SAM report holds a query's Dense-segs to sort them).
    cells: Box<[u32]>,
    /// The starts of `cells` that 32 bits do not hold, by cell: empty for every ordinary input.
    wide: WidePositions,
    pub(crate) strands: [Strand; 2],
    /// The rows' widths (`CDense_seg::GetWidths`): 3 on a translated row of a Std-seg's Dense-seg
    /// (both rows of TBLASTX's), `[1, 1]` where the Dense-seg has none.
    pub(crate) widths: [u32; 2],
    /// Whether it was made of Std-segs (`kTranslated`, tabular.cpp:918): its rows' coordinates
    /// and frames follow each row's strand, and it is never reversed.
    pub(crate) translated: bool,
    /// Whether the tabular formats reverse it (tabular.cpp:943-952): not translated, with
    /// strands, the first minus.
    pub(crate) first_minus: bool,
    /// Whether a row has a Std-seg interval that runs backwards (its `to` below its `from`), whose
    /// length is NCBI's wrapped `TSeqPos` (`std_dense_seg`): the row's stop is then NCBI's
    /// (`AlignRow::seq_stop`).
    pub(crate) wrapped: [bool; 2],
    /// Whether the segments of a Std-seg's Dense-seg do not cover a row's intervals
    /// (`std_dense_seg`): in a segment whose length no width decided, a row whose letters are not
    /// that length in its width, as a translated row's nucleotides past its last whole codon,
    /// which NCBI's conversion (`CreateDensegFromStdseg`) drops. The row's ends in the Dense-seg
    /// (`CAlnMap`'s, which the alignment display shows) are then not its range as stored
    /// (`GetSeqRange`, which the sorts and the query cover read: `ReadAlign::row_range_of`).
    pub(crate) truncated: bool,
}

impl PairDenseg {
    /// The Dense-seg of `starts` (two per segment, -1 to 2^63 - 1) and `lens` (one per segment),
    /// the first segment's `strands` and the rows' `widths`; neither translated nor reversed, no
    /// row wrapped (the fields say otherwise where they are set). The tests' maker: the readers
    /// make the cells in place (`of_cells`).
    #[cfg(test)]
    pub(crate) fn new(
        starts: &[SubjectPos],
        lens: impl IntoIterator<Item = u32>,
        strands: [Strand; 2],
        widths: [u32; 2],
    ) -> Self {
        let mut cells = Vec::with_capacity(starts.len() / 2 * 3);
        let mut wide = WidePositions::default();
        wide.push_cells(&mut cells, starts.iter().map(|&start| start as u64));
        cells.extend(lens);
        Self::of_cells(cells, wide, strands, widths)
    }

    /// The Dense-seg of `cells` (the starts, two per segment, then the lengths, one per segment,
    /// made with room for exactly these) and the side list `wide` of its starts; neither
    /// translated nor reversed, no row wrapped.
    #[inline]
    fn of_cells(
        cells: Vec<u32>,
        wide: WidePositions,
        strands: [Strand; 2],
        widths: [u32; 2],
    ) -> Self {
        debug_assert_eq!(cells.len() % 3, 0, "two starts and one length a segment");
        debug_assert_eq!(
            cells.capacity(),
            cells.len(),
            "cells made with their exact room"
        );
        PairDenseg {
            cells: cells.into_boxed_slice(),
            wide,
            strands,
            widths,
            translated: false,
            first_minus: false,
            wrapped: [false; 2],
            truncated: false,
        }
    }

    /// The starts in their cells with their side list (`subject_pos::StoredStarts`).
    #[inline(always)]
    pub(crate) fn stored_starts(&self) -> StoredStarts<'_> {
        StoredStarts {
            cells: &self.cells[..2 * self.numseg()],
            wide: &self.wide,
        }
    }

    /// The number of segments.
    #[inline(always)]
    pub(crate) fn numseg(&self) -> usize {
        self.cells.len() / 3
    }

    /// The start of cell `cell` (`2 * segment + row`): -1 for a gap.
    #[inline(always)]
    pub(crate) fn start(&self, cell: usize) -> SubjectPos {
        debug_assert!(cell < 2 * self.numseg());
        self.wide.decode(cell, self.cells[cell]) as SubjectPos
    }

    /// Whether the row of cell `cell` has letters in its segment (its start is not NCBI's -1).
    #[inline(always)]
    pub(crate) fn has_letters(&self, cell: usize) -> bool {
        debug_assert!(cell < 2 * self.numseg());
        self.cells[cell] != NARROW_NONE
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
    /// Whether each row has letters in a segment (a start that is not NCBI's -1): the one owner
    /// of a row without letters, whose `CAlnMap` reads throw (`Row <row> contains gaps only`:
    /// `x_GetSeqLeftSeg`, `x_GetSeqRightSeg`) where NCBI's report reads its range
    /// (`tabular_seqalign::RowPlan::gaps_only_read`; the XML and JSON reports read a Std-seg's
    /// own range first, which throws "Row is empty"), refused where NCBI reads it otherwise
    /// ([`PairDenseg::with_letters`]).
    #[inline]
    pub(crate) fn rows_with_letters(&self) -> [bool; 2] {
        let mut has = [false, false];
        for pair in self.cells[..2 * self.numseg()].chunks_exact(2) {
            has[0] |= pair[0] != NARROW_NONE;
            has[1] |= pair[1] != NARROW_NONE;
            if has[0] && has[1] {
                break;
            }
        }
        has
    }

    /// The Dense-seg where each row has letters (`rows_with_letters`), else LOSAT's refusal: the
    /// Dense-seg of a Dense-seg or Dense-diags Seq-align, whose rows' ranges NCBI's reports read
    /// through `CDense_seg` (not modelled), and the Dense-seg of Std-segs that `ReadAlign::dense_seg`
    /// gives to the reports that read a row of gaps only otherwise (the pairwise report).
    #[inline]
    pub(crate) fn with_letters(self) -> Result<Self, ReadStop> {
        if self.rows_with_letters() == [true, true] {
            Ok(self)
        } else {
            Err(ReadStop::Unsupported("an alignment row without letters"))
        }
    }

    /// The starts in the order of their cells (two per segment, -1 for a gap).
    #[inline]
    pub(crate) fn starts(&self) -> impl ExactSizeIterator<Item = SubjectPos> + Clone + '_ {
        self.cells[..2 * self.numseg()]
            .iter()
            .enumerate()
            .map(|(cell, &stored)| self.wide.decode(cell, stored) as SubjectPos)
    }

    /// The segments' lengths (in the rows' residues where it has widths).
    #[inline(always)]
    pub(crate) fn lens(&self) -> &[u32] {
        &self.cells[2 * self.numseg()..]
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
/// Lazy iterator over a result set's Seq-aligns without allocating a `Vec` or flattening nested
/// iterators: where `ungapped` is set, a Dense-diag or Std-seg of more than one segment yields
/// one `ReadAlign` per segment (`PrepareBlastUngappedSeqalign`); every other Seq-align yields as
/// is.
pub(crate) struct SetIter<'s, 'a> {
    set: std::slice::Iter<'s, V<'a>>,
    ungapped: bool,
    split: Option<(V<'a>, SegsVariant, V<'a>, usize, usize)>,
}

impl<'a> Iterator for SetIter<'_, 'a> {
    type Item = ReadAlign<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if let Some((align, variant, segs, idx, len)) = self.split {
            let piece = segs.item(idx);
            if idx + 1 < len {
                self.split = Some((align, variant, segs, idx + 1, len));
            } else {
                self.split = None;
            }
            return Some(ReadAlign::new(align, piece, variant, segs));
        }
        let &align = self.set.next()?;
        let (variant_idx, segs) = align.field(member::seq_align::SEGS).choice_index();
        let variant = SegsVariant::from_index(variant_idx);
        if self.ungapped && matches!(variant, SegsVariant::Dendiag | SegsVariant::Std) {
            let len = segs.len();
            if len > 1 {
                let piece = segs.item(0);
                self.split = Some((align, variant, segs, 1, len));
                return Some(ReadAlign::new(align, piece, variant, segs));
            }
        }
        Some(ReadAlign::new(align, None, variant, segs))
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let split_rem = self.split.map_or(0, |(_, _, _, idx, len)| len - idx);
        let low = self.set.len() + split_rem;
        let high = if self.ungapped { None } else { Some(low) };
        (low, high)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
/// Iterates the Seq-aligns of a result set as the formatter reads them without allocating a
/// `Vec`: where the search is ungapped (`ungapped`), a Seq-align of more than one Dense-diag or
/// Std-seg yields one `ReadAlign` per segment (`PrepareBlastUngappedSeqalign`); every other one
/// is yielded as is.
#[inline]
pub(crate) fn iter_set<'s, 'a>(set: &'s [V<'a>], ungapped: bool) -> SetIter<'s, 'a> {
    SetIter {
        set: set.iter(),
        ungapped,
        split: None,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
/// The Seq-aligns of a result set as the formatter reads them: where the search is ungapped
/// (`ungapped`), a Seq-align of more than one Dense-diag or Std-seg becomes one per segment
/// (`PrepareBlastUngappedSeqalign`); every other one is kept.
pub(crate) fn read_set<'a>(set: &[V<'a>], ungapped: bool) -> Vec<ReadAlign<'a>> {
    if !ungapped {
        return set
            .iter()
            .map(|&align| {
                let (variant_idx, segs) = align.field(member::seq_align::SEGS).choice_index();
                ReadAlign::new(align, None, SegsVariant::from_index(variant_idx), segs)
            })
            .collect();
    }
    let mut out = Vec::with_capacity(set.len());
    for &align in set {
        let (variant_idx, segs) = align.field(member::seq_align::SEGS).choice_index();
        let variant = SegsVariant::from_index(variant_idx);
        if matches!(variant, SegsVariant::Dendiag | SegsVariant::Std) && segs.len() > 1 {
            out.extend(
                segs.items()
                    .map(|piece| ReadAlign::new(align, Some(piece), variant, segs)),
            );
        } else {
            out.push(ReadAlign::new(align, None, variant, segs));
        }
    }
    out
}

/// The `Na-strand` of an ENUMERATED value: plus (1) and minus (2); every other value is read as
/// neither (`CAlnMap::IsPositiveStrand` takes it for plus, `CDense_seg::Reverse` keeps it).
fn strand(value: i64) -> Strand {
    match value {
        1 => Strand::Plus,
        2 => Strand::Minus,
        _ => Strand::Unknown,
    }
}

impl<'a> ReadAlign<'a> {
    /// The variant of the segments (`segs.Which()`): a piece's is `dendiag` or `std`.
    #[inline]
    pub(crate) fn variant(&self) -> &'static str {
        self.segs_variant.as_str()
    }

    /// The Dense-diags of a `dendiag` Seq-align: the piece's, else every one.
    fn diags(&self) -> Vec<V<'a>> {
        match self.piece_value() {
            Some(piece) => vec![piece],
            None => self.segs_view().items().collect(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:320-357
    /// `GetSeq_id` of `row`: a piece's (the Seq-align of one Dense-diag or Std-seg that
    /// `PrepareBlastUngappedSeqalign` makes) from its ids, a Std-seg's else from its location of
    /// the row (`std_seg_row_id`, as `seq_align_id` reads a Seq-align of Std-segs). A Dense-seg's
    /// and Std-segs' Seq-align are read from the segments held (`seq_align_id`'s reads of those
    /// variants, without reading the variant again); every other one, and a Dense-seg without
    /// the row (its exception), through `seq_align_id`.
    pub(crate) fn seq_id(&self, row: usize) -> Result<&'a ParsedSeqId, Stop> {
        let Some(piece) = self.piece_value() else {
            let segs = self.segs_view();
            return match self.segs_variant {
                SegsVariant::Denseg => match segs.field(member::dense_seg::IDS).item(row) {
                    Some(id) => Ok(id.seq_id()),
                    None => seq_align_id(self.align_value(), row),
                },
                SegsVariant::Std => segs
                    .items()
                    .find_map(|seg| std_seg_row_id(seg, row))
                    .ok_or_else(invalid_row),
                _ => seq_align_id(self.align_value(), row),
            };
        };
        let id = match self.segs_variant {
            SegsVariant::Dendiag => piece
                .get(member::dense_diag::IDS)
                .and_then(|ids| ids.item(row))
                .map(|id| id.seq_id()),
            SegsVariant::Std => std_seg_row_id(piece, row),
            _ => None,
        };
        id.ok_or_else(invalid_row)
    }

    /// The Seq-align's own score list (`GetScore()`, `None` where it has none): a piece's is its
    /// segment's.
    fn own_scores(&self) -> Option<V<'a>> {
        match self.piece_value() {
            Some(piece) => match self.segs_variant {
                SegsVariant::Dendiag => piece.get(member::dense_diag::SCORES),
                SegsVariant::Std => piece.get(member::std_seg::SCORES),
                _ => None,
            },
            None => self.align_value().get(member::seq_align::SCORE),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:229-270
    /// `GetAlnScores`: the scores of the Seq-align's list, and where it has no `e_value` or
    /// `sum_e` those of its first segment (a Dense-diag's, a Std-seg's or the Dense-seg's) read
    /// on top of the values already found. A score without an id is NCBI's unset member (`GetId()`), a value of the
    /// other kind its `CInvalidChoiceSelection`; the `use_this_gi` scores are not read by the
    /// tabular formats, but a `gi:` score that is no number throws there and is refused, as is a
    /// string of the `ext`'s list that does not convert (`ext_gis_convert`).
    pub(crate) fn scores(&self) -> Result<AlnScores, ReadStop> {
        if self.has_ext() {
            return self.ext_scores();
        }
        self.scores_of::<false>(&mut TableValues::default())
    }

    /// Whether the Seq-align has an `ext` (most have none), whose strings a read of the scores
    /// converts (`ext_gis_convert`).
    #[inline(always)]
    fn has_ext(&self) -> bool {
        self.align.member(member::seq_align::EXT.index()).is_some()
    }

    /// [`Self::scores`] of a Seq-align with an `ext`.
    #[cold]
    #[inline(never)]
    fn ext_scores(&self) -> Result<AlnScores, ReadStop> {
        let scores = self.display_scores()?;
        // A list of the scores is of GIs alone, which convert.
        if scores.listed == Listed::Ext {
            strings_convert(&self.ext_list(), ListReads::Scores)?;
        }
        Ok(scores)
    }

    /// [`Self::table_checked_scores`] of a Seq-align with an `ext`.
    #[cold]
    #[inline(never)]
    fn ext_table_scores(&self, table: &mut TableValues) -> Result<AlnScores, ReadStop> {
        let mut scores = self.scores_of::<true>(table)?;
        if scores.listed == Listed::Scores {
            // The table's list may still be the `ext`'s (GIs of the first segment's scores).
            self.ext_gis_convert(ListReads::Table)?;
        } else {
            scores.listed = Listed::Ext;
            // Both lists are the `ext`'s; the table converts each string that the scores do.
            strings_convert(&self.ext_list(), ListReads::Table)?;
        }
        Ok(scores)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:862-905
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1957-1968
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:992-995
    /// [`Self::scores`] as the alignment display and the organism report read them: by the `GetAlnScores` that keeps the
    /// strings of the `ext`'s list as they are, so one that does not convert stops nothing here
    /// (the lines that are matched with the list convert them: `PlannedQuery::lists_choose_lines`,
    /// `ParsedSubject::tax_deflines`).
    pub(crate) fn display_scores(&self) -> Result<AlnScores, ReadStop> {
        let mut scores = self.scores_of::<false>(&mut TableValues::default())?;
        if scores.listed == Listed::No && self.has_ext() {
            scores.listed = Listed::Ext;
        }
        Ok(scores)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:862-905
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4487-4515
    /// The Seq-align's "use this seqid" list as `reads` reads it (`use_this_seq::shows`): the GIs
    /// of its scores named `use_this_gi` or `gi:N` (its own list's, then its first segment's where
    /// the own list does not end the read), as `gi:N`; where it has none, the strings of its `ext`
    /// ([`Self::ext_list`]). Empty where it has neither. A score that does not read is
    /// [`Self::scores`]' and [`Self::table_values`]' to refuse.
    pub(crate) fn use_this_seq(&self, reads: ListReads) -> Result<Vec<Cow<'a, [u8]>>, ReadStop> {
        let mut gis = Vec::new();
        let ends = match self.own_scores() {
            Some(list) => listed_gis(list, reads, &mut gis)?,
            None => false,
        };
        if !ends {
            if let Some(list) = self.segment_scores()? {
                listed_gis(list, reads, &mut gis)?;
            }
        }
        if gis.is_empty() {
            return Ok(self.ext_list());
        }
        Ok(gis
            .into_iter()
            .map(|gi| Cow::Owned(format!("gi:{gi}").into_bytes()))
            .collect())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4417-4443
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4517-4522
    /// Refuses a list whose strings NCBI's conversion to GIs throws on: a `gi:` string that is no
    /// number, for the table also a number without a prefix. Asked of a Seq-align with an `ext`
    /// alone (`has_ext`).
    #[cold]
    #[inline(never)]
    fn ext_gis_convert(&self, reads: ListReads) -> Result<(), ReadStop> {
        strings_convert(&self.use_this_seq(reads)?, reads)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4446-4467
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3170-3204
    /// `CAlignFormatUtil::GetUseThisSequence`: where the first `ext` user object's type is the
    /// string `use_this_seqid`, the strings of each of its fields labelled `SEQIDS` whose data are
    /// strings, in order (`gi:N` or `seqid:ID`); none otherwise, nor for a piece of an ungapped
    /// Seq-align (`PrepareBlastUngappedSeqalign` makes it without an `ext`).
    /// [`Self::use_this_seq`] of either read where no score names a GI ([`Listed::Ext`]).
    pub(crate) fn ext_list(&self) -> Vec<Cow<'a, [u8]>> {
        let mut seqids = Vec::new();
        if self.piece.is_some() {
            return seqids;
        }
        let Some(Value::List(ext)) = self.align.member(member::seq_align::EXT.index()) else {
            return seqids;
        };
        let Some(user) = ext.first() else {
            return seqids;
        };
        if user
            .member(member::user_object::TYPE.index())
            .and_then(crate::writedb::deflines::object_id_str)
            != Some(b"use_this_seqid".as_slice())
        {
            return seqids;
        }
        let Some(Value::List(fields)) = user.member(member::user_object::DATA.index()) else {
            return seqids;
        };
        for field in fields {
            if field
                .member(member::user_field::LABEL.index())
                .and_then(crate::writedb::deflines::object_id_str)
                != Some(b"SEQIDS".as_slice())
            {
                continue;
            }
            let Some(Value::Choice(at, data)) = field.member(member::user_field::DATA.index())
            else {
                continue;
            };
            if *at != member::user_field::data::STRS.at {
                continue;
            }
            if let Value::List(strs) = data.as_ref() {
                seqids.extend(strs.iter().filter_map(|text| match text {
                    Value::Str(text) => Some(Cow::Borrowed(text.as_slice())),
                    _ => None,
                }));
            }
        }
        seqids
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
    /// [`Self::scores`] of the first Seq-align of a subject's run whose description table is
    /// checked later (`print_object`'s deferred `table_end`): each list that
    /// [`Self::table_hsp_num`] reads is also read as it reads it (`table_scores`), in the same
    /// pass, so that the error of either read ends here; the table's values it reads go into
    /// `table` (a [`TableValues::default`]).
    pub(crate) fn table_checked_scores(
        &self,
        table: &mut TableValues,
    ) -> Result<AlnScores, ReadStop> {
        if self.has_ext() {
            return self.ext_table_scores(table);
        }
        self.scores_of::<true>(table)
    }

    /// [`Self::scores`] without the `ext`'s list; with `TABLE`, the scores that `table_scores` reads too, of the own list
    /// and, where it has no score of a string id, of the first segment's, into `table`.
    #[inline(always)]
    fn scores_of<const TABLE: bool>(&self, table: &mut TableValues) -> Result<AlnScores, ReadStop> {
        let mut scores = AlnScores {
            score: -1,
            bit_score: -1.0,
            evalue: -1.0,
            num_ident: -1,
            sum_n: -1,
            comp_adjustment_method: 0,
            listed: Listed::No,
        };
        let mut named = false;
        if let Some(list) = self.own_scores() {
            let (has_score, own_named) = read_scores_of::<TABLE>(list, &mut scores, table)?;
            if has_score {
                return Ok(scores);
            }
            named = own_named;
        }
        if let Some(list) = self.segment_scores()? {
            if named {
                read_scores(list, &mut scores)?;
            } else {
                read_scores_of::<TABLE>(list, &mut scores, table)?;
            }
        }
        Ok(scores)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:66-81
    /// The score lists of the Seq-align that NCBI's SAM formatter reads
    /// (`CBlast_SAM_Formatter::Print`): a Dense-diag Seq-align's Dense-diags' lists in order
    /// (`CreateDensegFromDendiag` joins them into the Dense-seg's scores and `Print` swaps those
    /// into the Seq-align's), else the Seq-align's own list. The second: the list in the
    /// segments then (the Dense-diag Seq-align's own list after the swap; the Dense-seg's).
    fn sam_lists(&self) -> (Vec<V<'a>>, Option<V<'a>>) {
        match (self.piece_value(), self.segs_variant) {
            (None, SegsVariant::Dendiag) => (
                self.segs_view()
                    .items()
                    .filter_map(|diag| diag.get(member::dense_diag::SCORES))
                    .collect(),
                self.align_value().get(member::seq_align::SCORE),
            ),
            (None, SegsVariant::Denseg) => (
                self.own_scores().into_iter().collect(),
                self.segs_view().get(member::dense_seg::SCORES),
            ),
            _ => (self.own_scores().into_iter().collect(), None),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:161-176, :247-279
    /// The scores that the SAM record's tags show (`CSAM_CIGAR_Formatter::AddRow`): the first of
    /// each name of the Seq-align's lists ([`Self::sam_lists`]; a score without a string id is
    /// skipped), an integer of a real value cut to an `int` (one past the `int` range is refused:
    /// the cast is undefined).
    pub(crate) fn sam_tags(&self) -> Result<crate::report::sam::SamScores, ReadStop> {
        let mut tags = crate::report::sam::SamScores::default();
        for list in self.sam_lists().0 {
            for score in list.items() {
                let Some(("str", name)) = score.get(member::score::ID).map(|id| id.choice()) else {
                    continue;
                };
                let value = score.field(member::score::VALUE);
                let int = || -> Result<i32, ReadStop> {
                    match value.choice() {
                        ("int", n) => i32::try_from(n.int()).map_err(|_| {
                            ReadStop::Unsupported("an integer score outside the int range")
                        }),
                        (_, real) => {
                            let real = real.real();
                            if real.is_nan()
                                || real <= f64::from(i32::MIN) - 1.0
                                || real >= 2147483648.0
                            {
                                return Err(Stop::Undefined(
                                    "a real score past the int range cast to int",
                                )
                                .into());
                            }
                            Ok(real.trunc() as i32)
                        }
                    }
                };
                let float = || match value.choice() {
                    ("int", n) => n.int() as f64,
                    (_, real) => real.real(),
                };
                match name.str() {
                    b"score" if tags.score.is_none() => tags.score = Some(int()?),
                    b"e_value" if tags.evalue.is_none() => tags.evalue = Some(float()),
                    b"bit_score" if tags.bit_score.is_none() => tags.bit_score = Some(float()),
                    b"num_ident" if tags.num_ident.is_none() => tags.num_ident = Some(int()?),
                    _ => {}
                }
            }
        }
        Ok(tags)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-848
    /// `GetAlnScores` of the Seq-align that NCBI's SAM formatter sorts (`x_Print`): the
    /// Seq-align's lists ([`Self::sam_lists`]), and where they have no `e_value` or `sum_e` the
    /// list in its segments, as [`Self::scores`] reads them.
    pub(crate) fn sam_aln_scores(&self) -> Result<AlnScores, ReadStop> {
        let mut scores = AlnScores {
            score: -1,
            bit_score: -1.0,
            evalue: -1.0,
            num_ident: -1,
            sum_n: -1,
            comp_adjustment_method: 0,
            listed: Listed::No,
        };
        let (lists, segment_list) = self.sam_lists();
        let mut has_score = false;
        for list in lists {
            has_score |= read_scores(list, &mut scores)?;
        }
        if !has_score {
            if let Some(list) = segment_list {
                read_scores(list, &mut scores)?;
            }
        }
        Ok(scores)
    }

    /// The score list of the first segment that `GetAlnScores` and
    /// `GetSeqAlignSetCalcParamsFromASN` read where the Seq-align's own list holds none of theirs:
    /// a Dense-diag's or a Std-seg's (a piece's own), the Dense-seg's; `None` where it has none
    /// (also of discontinuous segments, which they do not read). `front()` of an empty list of
    /// Dense-diags or Std-segs reads memory the input does not decide.
    fn segment_scores(&self) -> Result<Option<V<'a>>, ReadStop> {
        let segs = self.segs_view();
        let first = |segs: V<'a>| {
            segs.item(0).ok_or_else(|| {
                ReadStop::from(Stop::Undefined(
                    "the first segment of a Seq-align's empty segment list",
                ))
            })
        };
        Ok(match (self.piece_value(), self.segs_variant) {
            (Some(piece), SegsVariant::Dendiag) => piece.get(member::dense_diag::SCORES),
            (Some(piece), SegsVariant::Std) => piece.get(member::std_seg::SCORES),
            (None, SegsVariant::Dendiag) => first(segs)?.get(member::dense_diag::SCORES),
            (None, SegsVariant::Std) => first(segs)?.get(member::std_seg::SCORES),
            (None, SegsVariant::Denseg) => segs.get(member::dense_seg::SCORES),
            _ => None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:558-566
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3160-3212
    /// Whether the Seq-align is of `type global` (`CanGetType()`, then `eType_global`), as
    /// `s_IsGlobalSeqAlign` reads the first of a query's Seq-aligns: a Dense-diag piece's type is
    /// its Seq-align's, a Std-seg piece has none (`PrepareBlastUngappedSeqalign`).
    pub(crate) fn is_global(&self) -> bool {
        if self.piece.is_some() && self.segs_variant == SegsVariant::Std {
            return false;
        }
        self.align_value()
            .get(member::seq_align::TYPE)
            .is_some_and(|kind| kind.int() == 1)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
    /// `hspNum` of `GetSeqAlignSetCalcParamsFromASN` of a subject's run of Seq-aligns whose first
    /// this is, which the description table reads first (`x_GetScoreInfoForTable`): the scores of
    /// the Seq-align's own list (`table_scores`), and where none of them has a string id those of
    /// its first segment (`segment_scores`). Not 0: the table takes its values from these scores
    /// and reads none of the run's segments (`GetSeqAlignSetCalcParams`).
    pub(crate) fn table_hsp_num(&self) -> Result<i64, ReadStop> {
        self.table_values().map(|table| table.hsp_num)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1531
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4471-4500
    /// The values that `GetSeqAlignSetCalcParamsFromASN` reads of these scores
    /// ([`Self::table_hsp_num`]'s reads), and no other score: where their `hsp_num` is not 0, all
    /// that the description table reads of the subject's run.
    pub(crate) fn table_values(&self) -> Result<TableValues, ReadStop> {
        let table = self.table_scores_alone()?;
        if self.has_ext() {
            self.ext_gis_convert(ListReads::Table)?;
        }
        Ok(table)
    }

    /// [`Self::table_values`] without the conversion of the list's strings.
    fn table_scores_alone(&self) -> Result<TableValues, ReadStop> {
        let mut table = TableValues::default();
        if let Some(list) = self.own_scores() {
            if table_scores(list, &mut table)? {
                return Ok(table);
            }
        }
        if let Some(list) = self.segment_scores()? {
            table_scores(list, &mut table)?;
        }
        Ok(table)
    }

    /// Whether [`Self::table_hsp_num`] reads and is not 0: the list's strings are converted only
    /// where the scores give a number.
    pub(crate) fn gives_hsp_num(&self) -> bool {
        self.table_scores_alone()
            .is_ok_and(|table| table.hsp_num != 0)
            && (!self.has_ext() || self.ext_gis_convert(ListReads::Table).is_ok())
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:520-592
    /// `GetNamedScore` of an integer: the first score of the Seq-align's own list with the string
    /// id `name`, a real value cut to an `int` (one past the `int` range is refused: the cast is
    /// undefined).
    pub(crate) fn named_int(&self, name: &str) -> Result<Option<i64>, ReadStop> {
        match self.named(name) {
            None => Ok(None),
            Some(value) => match value.choice() {
                ("int", n) => Ok(Some(n.int())),
                (_, real) => {
                    let real = real.real();
                    if real.is_nan() || real <= f64::from(i32::MIN) - 1.0 || real >= 2147483648.0 {
                        return Err(
                            Stop::Undefined("a real score past the int range cast to int").into(),
                        );
                    }
                    Ok(Some(real.trunc() as i64))
                }
            },
        }
    }

    /// `GetNamedScore` of a real number.
    pub(crate) fn named_real(&self, name: &str) -> Option<f64> {
        self.named(name).map(|value| match value.choice() {
            ("int", n) => n.int() as f64,
            (_, real) => real.real(),
        })
    }

    /// The value that `x_GetNamedScore` finds for `name`.
    fn named(&self, name: &str) -> Option<V<'a>> {
        self.own_scores()?.items().find_map(|score| {
            match score.get(member::score::ID).map(|id| id.choice()) {
                Some(("str", text)) if text.str() == name.as_bytes() => {
                    Some(score.field(member::score::VALUE))
                }
                _ => None,
            }
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:913-941
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1490
    /// The Dense-seg that the tabular formats read of this Seq-align: a Std-seg Seq-align's
    /// (`std_dense_seg`; of two nucleotide rows, `both_nucleotide`, TBLASTX's, translated by
    /// `CreateTranslatedDensegFromNADenseg`), a Dense-diag Seq-align's or the Dense-seg
    /// (`pair_dense_seg`). Of discontinuous segments, `GetDenseg()` of the segments' CHOICE
    /// throws NCBI's `CInvalidChoiceSelection` (also in `GetAlignmentLength`, which the
    /// pairwise report's description table reads). Each row has letters
    /// ([`PairDenseg::with_letters`]); `converted_dense_seg` gives a Std-seg's also where a row
    /// has none.
    #[inline]
    pub(crate) fn dense_seg(&self, both_nucleotide: bool) -> Result<PairDenseg, ReadStop> {
        match self.segs_variant {
            SegsVariant::Std => self.std_dense_seg(both_nucleotide)?.with_letters(),
            SegsVariant::Disc => Err(ReadStop::Stop(Stop::InvalidSelection {
                module: "NCBI-Seqalign",
                type_name: "Seq-align.segs",
                required: "denseg",
                current: "disc",
            })),
            _ => self.pair_dense_seg(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:913-941
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:170-180
    /// `dense_seg` as NCBI converts it, a Std-seg's (`CreateDensegFromStdseg`, which reads no
    /// row's letters) also where a row has no letters (the Seq-align of a gap's Std-seg that
    /// `PrepareBlastUngappedSeqalign` makes of a TBLASTX HSP): for the reports whose reads of
    /// that row are NCBI's exceptions, the tabular formats' `CAlnMap` reads
    /// (`tabular_seqalign::RowPlan::gaps_only_read`) and the XML and JSON reports' `GetSeqRange`
    /// of the Std-seg ("Row is empty"), read before any other of the row.
    #[inline]
    pub(crate) fn converted_dense_seg(
        &self,
        both_nucleotide: bool,
    ) -> Result<PairDenseg, ReadStop> {
        match self.segs_variant {
            SegsVariant::Std => self.std_dense_seg(both_nucleotide),
            _ => self.dense_seg(both_nucleotide),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-681
    /// `GetAlignmentLength` of a Std-seg Seq-align without NCBI's `kTranslation`: the last
    /// column plus one of the `CAlnMap` of its `CreateDensegFromStdseg` (`std_dense_seg`), the sum of
    /// the segments' lengths, which `CAlnMap` reads also where a row has no letters (the Seq-align of
    /// a gap's Std-seg that `PrepareBlastUngappedSeqalign` makes, whose `GetSeqRange` of that row
    /// throws only where the description table reads it).
    pub(crate) fn std_alignment_length(&self) -> Result<usize, ReadStop> {
        let ds = self.std_dense_seg(false)?;
        Ok(ds.lens().iter().fold(0u32, |n, &len| n.wrapping_add(len)) as usize)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1150-1210
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:241-270
    /// The Dense-seg of a Dense-diag Seq-align (`CreateDensegFromDendiag`: the segments of its
    /// Dense-diags in order), or the Dense-seg as it is. The Dense-seg must have two rows, two
    /// ids, each vector one entry per row and segment (strands also none), at least one segment
    /// and letters in each row: NCBI's `CAlnMap` reads its vectors without a check.
    pub(crate) fn pair_dense_seg(&self) -> Result<PairDenseg, ReadStop> {
        match self.segs_variant {
            SegsVariant::Denseg => self.dense_seg_pair(),
            SegsVariant::Dendiag => self.dense_diags_pair(),
            _ => Err(ReadStop::Unsupported(
                "segments other than a Dense-seg, Dense-diags or Std-segs",
            )),
        }
    }

    /// `pair_dense_seg` of a Dense-seg: its lists read as the reader keeps them (`IntList`), the
    /// starts and the lengths stored in cells made with their exact room (`Int4` starts copied
    /// as their bits, `subject_pos::int4_cells`), the first segment's strands read in place.
    fn dense_seg_pair(&self) -> Result<PairDenseg, ReadStop> {
        let ds = self.segs_view();
        check_rows(ds, member::dense_seg::DIM, member::dense_seg::IDS)?;
        let numseg = ds.field(member::dense_seg::NUMSEG).int();
        let lens = ds.field(member::dense_seg::LENS).int_list();
        if usize::try_from(numseg).ok() != Some(lens.len()) {
            return Err(ReadStop::Unsupported(
                "a Dense-seg whose number of segments is not that of its lengths",
            ));
        }
        let starts = ds.field(member::dense_seg::STARTS).int_list();
        let strands = ds.get(member::dense_seg::STRANDS).map(V::int_list);
        let strand_count = strands.map_or(0, IntList::len);
        if strand_count != 0 && strand_count != starts.len() {
            return Err(ReadStop::Unsupported(
                "a Dense-seg whose starts or strands are not one per row and segment",
            ));
        }
        check_counts(lens.len(), starts.len())?;
        let mut cells = Vec::with_capacity(3 * lens.len());
        let mut wide = WidePositions::default();
        let copied = match starts {
            IntList::Int4s(int4s) => int4_cells(int4s, &mut cells),
            _ => false,
        };
        if !copied {
            wide.push_cells(&mut cells, starts.iter().map(|start| start as u64));
        }
        cells.extend(lens.iter().map(length_cell));
        let first = |at: usize| strands.and_then(|list| list.get(at));
        let mut pair = PairDenseg::of_cells(
            cells,
            wide,
            [first(0), first(1)].map(|s| s.map_or(Strand::Plus, strand)),
            [1, 1],
        );
        pair.first_minus = first(0) == Some(2);
        check_pair(pair.stored_starts(), pair.lens(), pair.widths)?;
        pair.with_letters()
    }

    /// `pair_dense_seg` of Dense-diags (`CreateDensegFromDendiag`): each Dense-diag a segment, its
    /// starts and its length stored in cells made with their exact room, the strands those of the
    /// first Dense-diag (every Dense-diag has strands, or none has).
    fn dense_diags_pair(&self) -> Result<PairDenseg, ReadStop> {
        let diags = self.diags();
        let numseg = diags.len();
        let mut cells = vec![0; 3 * numseg];
        let mut wide = WidePositions::default();
        let (mut first_strands, mut with_strands) = (None, 0usize);
        for (seg, &diag) in diags.iter().enumerate() {
            check_rows(diag, member::dense_diag::DIM, member::dense_diag::IDS)?;
            let starts = diag.field(member::dense_diag::STARTS).int_list();
            if starts.len() != 2 {
                return Err(ReadStop::Unsupported(
                    "a Dense-diag whose starts are not one per row",
                ));
            }
            for (row, start) in starts.iter().enumerate() {
                let cell = 2 * seg + row;
                cells[cell] = wide.encode(cell, start as u64);
            }
            cells[2 * numseg + seg] = length_cell(diag.field(member::dense_diag::LEN).int());
            if let Some(list) = diag.get(member::dense_diag::STRANDS) {
                let strands = list.int_list();
                if strands.len() != 2 {
                    return Err(ReadStop::Unsupported(
                        "a Dense-diag whose strands are not one per row",
                    ));
                }
                first_strands = first_strands.or(Some(strands));
                with_strands += 1;
            } else if with_strands != 0 {
                return Err(ReadStop::Unsupported(
                    "Dense-diags of which only some have strands",
                ));
            }
        }
        if with_strands != 0 && with_strands != numseg {
            return Err(ReadStop::Unsupported(
                "Dense-diags of which only some have strands",
            ));
        }
        check_counts(numseg, 2 * numseg)?;
        let first = |at: usize| first_strands.and_then(|list: IntList<'_>| list.get(at));
        let mut pair = PairDenseg::of_cells(
            cells,
            wide,
            [first(0), first(1)].map(|s| s.map_or(Strand::Plus, strand)),
            [1, 1],
        );
        pair.first_minus = first(0) == Some(2);
        check_pair(pair.stored_starts(), pair.lens(), pair.widths)?;
        pair.with_letters()
    }

    /// The Std-segs of a Std-seg Seq-align: the piece's, else every one.
    fn std_segs(&self) -> Vec<V<'a>> {
        match self.piece_value() {
            Some(piece) => vec![piece],
            None => self.segs_view().items().collect(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:726-948
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:953-1000
    /// `CreateDensegFromStdseg` of the Std-segs (without a `SSeqIdChooser`), then where both
    /// rows are nucleotide (`both_nucleotide`) `CreateTranslatedDensegFromNADenseg`. Each Std-seg
    /// is a segment, each location a row (an interval its start and length, an empty location a
    /// gap); the first Std-seg's rows decide the dimension, the ids (each later location's id
    /// must equal its row's, `SerialEquals`) and each row's strand (the first interval's that has
    /// one, each later one equal); a segment's length is its first row's with letters, divided by
    /// 3 where another row's is a third of it (that row of width 1, the first of width 3) or
    /// where its first row with letters has the width 3 of another segment; widths that a
    /// segment does not decide are none where no segment decides any (the rows of equal
    /// lengths, TBLASTX's). NCBI's exceptions (`CSeqalignException::eInvalidInputAlignment`) are
    /// its own; a location of another kind, which NCBI reads through a null Seq-id, and a
    /// Std-seg of more rows than the first, read past NCBI's vectors, are refused. A row may have
    /// no letters (`PairDenseg::rows_with_letters`), as in NCBI's conversion.
    fn std_dense_seg(&self, both_nucleotide: bool) -> Result<PairDenseg, ReadStop> {
        let thrown = |line: u32, message: String| -> ReadStop {
            Stop::Exception(seq_align_exception(
                line,
                "CSeqalignException::eInvalidInputAlignment",
                message,
            ))
            .into()
        };
        let lengths_not_accurate = |line| {
            thrown(
                line,
                "CreateDensegFromStdseg(): Std-seg segment lengths not accurate!".into(),
            )
        };
        #[derive(Default)]
        struct StdRow {
            width: u32,
            strand: i64,
            // An interval that runs backwards, a position of 2^32 or more.
            wrapped: bool,
            wide: bool,
        }
        let segs = self.std_segs();
        let mut lens: Vec<u32> = Vec::with_capacity(segs.len());
        // The starts as the Dense-seg stores them (`subject_pos::narrow`, -1 as `NARROW_NONE`),
        // cell `dim * segment + row`, in the cells that then take the lengths: made with the room
        // of two rows (`PairDenseg::of_cells`).
        let mut cells: Vec<u32> = Vec::with_capacity(segs.len().saturating_mul(3));
        let mut wide = WidePositions::default();
        let mut rows: Vec<StdRow> = Vec::new();
        let mut determined: Vec<bool> = Vec::with_capacity(segs.len());
        let mut ids: Vec<&ParsedSeqId> = Vec::new();
        let mut row_lens: Vec<u32> = Vec::new();
        let mut dim = 0usize;
        for (seg, ss) in segs.iter().enumerate() {
            lens.push(0);
            row_lens.clear();
            determined.push(false);
            let mut row = 0usize;
            for loc in ss.field(member::std_seg::LOC).items() {
                if seg == 0 {
                    rows.push(StdRow::default());
                } else if row >= dim {
                    return Err(ReadStop::Unsupported(
                        "a Std-seg of more rows than the first, which NCBI BLAST+ reads past its \
                         vectors",
                    ));
                }
                let (variant, value) = loc.choice();
                let seq_id = match variant {
                    "int" => {
                        let from = seq_pos(value.field(member::seq_interval::FROM))?;
                        let to = seq_pos(value.field(member::seq_interval::TO))?;
                        // The query's row (0) is NCBI's `TSeqPos` (the reader's `Uint4`), whose
                        // start past 2^31 - 1 is refused as before; in another row a `from` of
                        // 2^31 or more is a subject's of 2^31 letters or more, its true value
                        // (Owner 2026-11-30 Q-LS-OUT=A; below 2^63, `seq_pos`).
                        if row == 0 && from > i32::MAX as u64 {
                            return Err(ReadStop::Unsupported(
                                "a Std-seg interval that starts past 2^31 - 1",
                            ));
                        }
                        cells.push(wide.encode(cells.len(), from));
                        // NCBI's `TSeqPos` length (`to - from + 1` with its wrap, the low 32 bits
                        // of the same sum in 64 bits): a segment's letters below 2^32. Where the
                        // interval runs backwards (`to` below `from`) the length wraps and the
                        // row ends at NCBI's `TSeqPos` stop, the low 32 bits (`wrapped`,
                        // `AlignRow::seq_stop`): in a row whose positions are all below 2^32,
                        // the interval's `to`. A row that also holds a position of 2^32 or more,
                        // which NCBI does not read, has no such stop.
                        let std_row = &mut rows[row];
                        std_row.wrapped |= to < from;
                        std_row.wide |= from.max(to) > u64::from(u32::MAX);
                        if std_row.wrapped && std_row.wide {
                            return Err(ReadStop::Unsupported(
                                "a Std-seg row with an interval that runs backwards and a \
                                 position past 2^32 - 1",
                            ));
                        }
                        let row_len = to.wrapping_sub(from).wrapping_add(1) as u32;
                        row_lens.push(row_len);
                        let seg_len = &mut lens[seg];
                        let mut width = 0;
                        if *seg_len == 0 {
                            *seg_len = row_len;
                        } else if row_len.wrapping_mul(3) == *seg_len {
                            *seg_len /= 3;
                            width = 1;
                        } else if row_len / 3 == *seg_len {
                            width = 3;
                        } else if row_len != *seg_len {
                            return Err(lengths_not_accurate(801));
                        }
                        if width > 0 {
                            determined[seg] = true;
                            if std_row.width > 0 && std_row.width != width {
                                return Err(lengths_not_accurate(809));
                            }
                            std_row.width = width;
                        }
                        if let Some(strand) = value.get(member::seq_interval::STRAND) {
                            let strand = strand.int();
                            if seg == 0 || std_row.strand == 0 {
                                std_row.strand = strand;
                            } else if std_row.strand != strand {
                                return Err(thrown(
                                    827,
                                    "CreateDensegFromStdseg(): Inconsistent strands!".into(),
                                ));
                            }
                        }
                        value.field(member::seq_interval::ID).seq_id()
                    }
                    "empty" => {
                        cells.push(NARROW_NONE);
                        if seg == 0 {
                            rows[row].strand = 0;
                        }
                        row_lens.push(0);
                        value.seq_id()
                    }
                    _ => {
                        return Err(ReadStop::Unsupported(
                            "a Std-seg location other than an interval or an empty location, \
                             whose Seq-id NCBI BLAST+ reads through a null pointer",
                        ))
                    }
                };
                if seg == 0 {
                    ids.push(seq_id);
                } else if ids[row] != seq_id {
                    let mut text = b"CreateDensegFromStdseg(): Seq-ids: ".to_vec();
                    crate::seqid::label::fasta(ids[row], &mut text);
                    text.extend_from_slice(b" and ");
                    crate::seqid::label::fasta(seq_id, &mut text);
                    text.extend_from_slice(
                        b" are not identical! Without the OM it cannot be determined if they \
                          belong to the same sequence. Define and pass ChooseSeqId to resolve \
                          seq-ids.",
                    );
                    return Err(Stop::Exception(seq_align_exception(
                        861,
                        "CSeqalignException::eInvalidInputAlignment",
                        text,
                    ))
                    .into());
                }
                row += 1;
                if seg == 0 {
                    dim += 1;
                }
            }
            let ss_dim = ss.get(member::std_seg::DIM).map_or(2, |dim| dim.int());
            if i64::try_from(dim).ok() != Some(ss_dim) || row != dim {
                return Err(thrown(
                    873,
                    "CreateDensegFromStdseg(): Inconsistent dimentions!".into(),
                ));
            }
            if determined[seg] {
                let seg_len = lens[seg];
                for row in 0..dim {
                    let row_len = row_lens[row];
                    if row_len > 0 {
                        let width = if row_len == seg_len.wrapping_mul(3) {
                            3
                        } else if row_len == seg_len {
                            1
                        } else {
                            0
                        };
                        if rows[row].width > 0 && rows[row].width != width {
                            return Err(lengths_not_accurate(889));
                        }
                        rows[row].width = width;
                    }
                }
            }
        }
        // The lengths of the segments that no width decided, from their first row with letters.
        // Each row with letters in such a segment has its first's letters (above): where the
        // length in the row's width is not those letters, the Dense-seg does not cover the row's
        // interval (`PairDenseg::truncated`; a nucleotide row's letters past its last whole
        // codon, which NCBI drops). A segment that a width decided covers each row exactly, or
        // throws (`lengths_not_accurate(889)`).
        let (mut failure, mut success, mut truncated) = (false, false, false);
        for seg in 0..lens.len() {
            if determined[seg] {
                success = true;
                continue;
            }
            if let Some(row) = (0..dim).find(|&row| cells[seg * dim + row] != NARROW_NONE) {
                let letters = u64::from(lens[seg]);
                match rows[row].width {
                    3 => lens[seg] /= 3,
                    0 => failure = true,
                    _ => {}
                }
                truncated |= (0..dim).any(|row| {
                    cells[seg * dim + row] != NARROW_NONE
                        && rows[row].width > 0
                        && u64::from(lens[seg]) * u64::from(rows[row].width) != letters
                });
            }
        }
        let has_widths = match (failure, success) {
            (true, true) => {
                return Err(thrown(
                    929,
                    "CreateDensegFromStdseg(): Some widths cannot be determined!".into(),
                ))
            }
            (true, false) => false,
            _ => true,
        };
        if dim != 2 {
            return Err(ReadStop::Unsupported("an alignment of other than two rows"));
        }
        let mut pair_widths = [1, 1];
        if both_nucleotide {
            if has_widths {
                return Err(thrown(
                    965,
                    "CSeq_align::CreateTranslatedDensegFromNADenseg(): Widths already exist for \
                     the original alignment"
                        .into(),
                ));
            }
            for (seg, len) in lens.iter_mut().enumerate() {
                if *len % 3 != 0 {
                    return Err(thrown(
                        985,
                        format!(
                            "CSeq_align::CreateTranslatedDensegFromNADenseg(): Length of segment \
                             {seg} is not divisible by 3."
                        ),
                    ));
                }
                *len /= 3;
            }
            pair_widths = [3, 3];
        } else if has_widths {
            if rows.iter().any(|r| r.width == 0) {
                return Err(ReadStop::Unsupported(
                    "a Std-seg Seq-align whose rows have no letters in the segments that decide \
                     the widths",
                ));
            }
            pair_widths = [rows[0].width, rows[1].width];
        }
        check_counts(lens.len(), cells.len())?;
        check_pair(
            StoredStarts {
                cells: &cells,
                wide: &wide,
            },
            &lens,
            pair_widths,
        )?;
        cells.extend_from_slice(&lens);
        let mut pair = PairDenseg::of_cells(
            cells,
            wide,
            [strand(rows[0].strand), strand(rows[1].strand)],
            pair_widths,
        );
        pair.translated = true;
        pair.wrapped = [rows[0].wrapped, rows[1].wrapped];
        pair.truncated = truncated;
        Ok(pair)
    }
}

/// A `TSeqPos` of a Seq-loc (an interval's `from` and `to`, a point's `point`): an INTEGER of
/// the `Uint4` range, which NCBI's reader takes, or in a subject row of a Seq-align of a BLAST
/// archive's results an interval's position to 2^63 - 1 (`Storage::UnsignedPosition`,
/// `read::wide_interval`: a subject's position of 2^32 or more, its true value; Owner 2026-11-30
/// Q-LS-OUT=A). The reader takes no `-`.
fn seq_pos(value: V<'_>) -> Result<u64, ReadStop> {
    u64::try_from(value.int())
        .map_err(|_| ReadStop::Unsupported("a Seq-loc position outside 0 to 2^63 - 1"))
}

/// The cell of a Dense-seg's or Dense-diag's segment length `len`: a length outside `u32` is
/// stored one past its range, 2^31 - 2 (`check_pair` refuses it).
#[inline(always)]
fn length_cell(len: i64) -> u32 {
    u32::try_from(len).unwrap_or(u32::MAX)
}

/// The counts of a pair Dense-seg's vectors, before its cells are made: at least one segment
/// (`numseg`; NCBI's last segment of none is undefined) and two `starts` a segment.
#[inline]
fn check_counts(numseg: usize, starts: usize) -> Result<(), ReadStop> {
    if numseg == 0 {
        return Err(Stop::Undefined("the last segment of an alignment without one").into());
    }
    if starts != 2 * numseg {
        return Err(ReadStop::Unsupported(
            "a Dense-seg whose starts or strands are not one per row and segment",
        ));
    }
    Ok(())
}

/// That a pair Dense-seg's starts `starts` (two per segment, in their cells) and lengths `lens`, of
/// the rows' `widths`, hold the rows' ranges: the lengths to 2^31 - 2; then
/// segment by segment the query row's (0) start from -1 to 2^31 - 1 (NCBI's `TSignedSeqPos`) and
/// the subject row's from -1 (a start of 2^31 or more is a long subject's true position, which a
/// BLAST archive's subject row holds: `Storage::Position`) with the segment's letters ending
/// below 2^63 (a row's letters are `PairDenseg::rows_with_letters`). The first start outside its
/// row's range names the refusal. The one check of a Dense-seg's, a
/// Dense-diag's (`ReadAlign::pair_dense_seg`) and a Std-seg's (`ReadAlign::std_dense_seg`)
/// rows, read in their cells (`subject_pos::narrow`) before or once they are the Dense-seg's: by
/// reference, so that a Std-seg's cells are checked where they are made, without a copy.
#[inline]
fn check_pair(starts: StoredStarts<'_>, lens: &[u32], widths: [u32; 2]) -> Result<(), ReadStop> {
    if lens.iter().any(|&len| len >= i32::MAX as u32) {
        return Err(ReadStop::Unsupported(
            "a segment length outside 0 to 2^31 - 2",
        ));
    }
    for (seg, (pair, &len)) in starts.cells.chunks_exact(2).zip(lens).enumerate() {
        // -1 is `NARROW_NONE`, 0 to 2^31 - 1 their own values; any other start (an escaped one is
        // below -1 or past 2^32 - 3) is stored above 2^31 - 1.
        if pair[0] > i32::MAX as u32 && pair[0] != NARROW_NONE {
            return Err(ReadStop::Unsupported(
                "a segment start outside -1 to 2^31 - 1",
            ));
        }
        // A start stored as its value (-1 to 2^32 - 3) ends its letters (a length below 2^31 - 1
        // of a width below 2^32) below 2^63; an escaped one is checked at its value.
        if pair[1] == NARROW_ESCAPE {
            let start = starts.get(2 * seg + 1);
            let letters = SubjectPos::from(len) * SubjectPos::from(widths[1].max(1));
            if start < -1 || start.checked_add(letters).is_none() {
                return Err(ReadStop::Unsupported(
                    "a segment start below -1 or whose letters end past 2^63 - 1",
                ));
            }
        }
    }
    Ok(())
}

/// A Dense-seg's or Dense-diag's rows: two (`dim`, 2 by default) and two ids.
fn check_rows(value: V<'_>, dim: M, ids: M) -> Result<(), ReadStop> {
    if value.get(dim).is_some_and(|dim| dim.int() != 2) || value.field(ids).len() != 2 {
        return Err(ReadStop::Unsupported("an alignment of other than two rows"));
    }
    Ok(())
}

/// Refuses the strings `list` of a "use this seqid" list where NCBI's conversion to GIs throws on
/// one that `reads` converts ([`ReadAlign::ext_gis_convert`]).
fn strings_convert(list: &[Cow<'_, [u8]>], reads: ListReads) -> Result<(), ReadStop> {
    let read = |string: &&Cow<'_, [u8]>| reads == ListReads::Table || string.starts_with(b"gi:");
    if list.iter().filter(read).all(|string| converts(&[string])) {
        return Ok(());
    }
    Err(ReadStop::Unsupported(
        "a use_this_seqid string that NCBI BLAST+ cannot convert to a GI, where it throws",
    ))
}

/// `s_GetBlastScore` of `list` into `scores`: whether it has an `e_value` or `sum_e`.
fn read_scores(list: V<'_>, scores: &mut AlnScores) -> Result<bool, ReadStop> {
    read_scores_of::<false>(list, scores, &mut TableValues::default())
        .map(|(has_score, _)| has_score)
}

/// [`read_scores`]; with `TABLE`, each score that `table_scores` reads besides is read as it
/// reads it (`seq_hspnum` and the other `seq_` scores of `GetSeqAlignSetCalcParamsFromASN`), its
/// value into `table`. Whether the list has an `e_value` or `sum_e`, and whether it has a score
/// of a string id.
#[inline(always)]
fn read_scores_of<const TABLE: bool>(
    list: V<'_>,
    scores: &mut AlnScores,
    table: &mut TableValues,
) -> Result<(bool, bool), ReadStop> {
    let mut has_score = false;
    let mut named = false;
    for score in list.items() {
        let Some(id) = score.get(member::score::ID) else {
            return Err(Stop::Unassigned {
                type_name: "Score",
                member: "id",
            }
            .into());
        };
        let ("str", name) = id.choice() else {
            continue;
        };
        named = true;
        let value = score.field(member::score::VALUE);
        let int = || match value.choice() {
            ("int", n) => Ok(n.int()),
            (current, _) => Err(ReadStop::Stop(Stop::InvalidSelection {
                module: "NCBI-Seqalign",
                type_name: "Score.value",
                required: "int",
                current,
            })),
        };
        let real = || match value.choice() {
            ("real", x) => Ok(x.real()),
            (current, _) => Err(ReadStop::Stop(Stop::InvalidSelection {
                module: "NCBI-Seqalign",
                type_name: "Score.value",
                required: "real",
                current,
            })),
        };
        match name.str() {
            b"score" => scores.score = int()?,
            b"bit_score" => scores.bit_score = real()?,
            b"e_value" | b"sum_e" => {
                scores.evalue = real()?;
                has_score = true;
            }
            b"use_this_gi" => {
                // `use_this_seq` lists it.
                int()?;
                scores.listed = Listed::Scores;
            }
            b"sum_n" => {
                scores.sum_n = int()?;
                if TABLE {
                    table.sum_n = scores.sum_n;
                }
            }
            b"comp_adjustment_method" => {
                scores.comp_adjustment_method = i32::try_from(int()?).unwrap_or(-1);
            }
            b"num_ident" => scores.num_ident = int()?,
            text if text.starts_with(b"gi:") => {
                if gi_of_name(text).is_none() {
                    return Err(ReadStop::Unsupported(GI_THROWS));
                }
                scores.listed = Listed::Scores;
            }
            b"seq_evalue" | b"seq_bit_score" | b"seq_total_bit_score" | b"seq_align_totlen"
                if TABLE =>
            {
                real()?;
                table.set(name.str(), value);
            }
            b"seq_percent_coverage" | b"seq_hspnum" if TABLE => {
                int()?;
                table.set(name.str(), value);
            }
            b"seq_percent_identity" if TABLE => table.set(name.str(), value),
            _ => {}
        }
    }
    Ok((has_score, named))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4361-4410
/// `s_GetBlastScore` of `GetSeqAlignSetCalcParamsFromASN` over `list`: whether a score has a
/// string id; `table` takes the value of each score it reads ([`TableValues`]). Each score it reads is read as it
/// reads it: one without an id is NCBI's unset member (`GetId()`), a value of the other kind
/// (`GetInt()`, `GetReal()`) its `CInvalidChoiceSelection`; `seq_percent_identity` is read as
/// either kind and else not at all; a `gi:` name that is no number throws, which is refused (as
/// `read_scores` refuses it).
fn table_scores(list: V<'_>, table: &mut TableValues) -> Result<bool, ReadStop> {
    let mut has_score = false;
    for score in list.items() {
        let Some(id) = score.get(member::score::ID) else {
            return Err(Stop::Unassigned {
                type_name: "Score",
                member: "id",
            }
            .into());
        };
        let ("str", name) = id.choice() else {
            continue;
        };
        has_score = true;
        let value = score.field(member::score::VALUE);
        let read = |required: &'static str| match value.choice() {
            (current, value) if current == required => Ok(value),
            (current, _) => Err(ReadStop::Stop(Stop::InvalidSelection {
                module: "NCBI-Seqalign",
                type_name: "Score.value",
                required,
                current,
            })),
        };
        match name.str() {
            b"seq_evalue" | b"seq_bit_score" | b"seq_total_bit_score" | b"seq_align_totlen" => {
                read("real")?;
                table.set(name.str(), value);
            }
            b"seq_percent_coverage" | b"score" | b"use_this_gi" | b"sum_n" | b"seq_hspnum" => {
                read("int")?;
                table.set(name.str(), value);
            }
            b"seq_percent_identity" => table.set(name.str(), value),
            text if text.starts_with(b"gi:") && gi_of_name(text).is_none() => {
                return Err(ReadStop::Unsupported(GI_THROWS));
            }
            _ => {}
        }
    }
    Ok(has_score)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:246-266
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4400-4410
/// The GIs of the scores of `list` named `use_this_gi` or `gi:N`, into `gis`: whether the list
/// ends the reads of `reads` (an `e_value` or `sum_e`; for the table any score with a string id),
/// so that the first segment's is not read.
fn listed_gis(list: V<'_>, reads: ListReads, gis: &mut Vec<i64>) -> Result<bool, ReadStop> {
    let mut ends = false;
    for score in list.items() {
        let Some(("str", name)) = score.get(member::score::ID).map(|id| id.choice()) else {
            continue;
        };
        ends |= reads == ListReads::Table;
        match name.str() {
            b"e_value" | b"sum_e" => ends = true,
            b"use_this_gi" => {
                if let ("int", gi) = score.field(member::score::VALUE).choice() {
                    gis.push(i64::from(gi.int() as u32));
                }
            }
            text if text.starts_with(b"gi:") => {
                gis.push(gi_of_name(text).ok_or(ReadStop::Unsupported(GI_THROWS))?);
            }
            _ => {}
        }
    }
    Ok(ends)
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:147-170
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-240
/// `GetSeqRange` of `row` of a Seq-align whose Dense-seg is `ds` (`dense_seg`), from and to as
/// `TSeqPos`: on a minus row (the first segment's strand) the start of its last segment with
/// letters and the end of its first, else the start of its first and the end of its last.
/// `ds` comes from a Dense-seg Seq-align; a Dense-diag Seq-align combines its diagonals' ranges
/// (`ReadAlign::seq_range`). The positions are 64-bit: a subject row's never wrap (Owner
/// 2026-11-30 Q-LS-OUT=A), the query row's (0) are NCBI's `TSeqPos` (`AlignRow::seq_pos`: a
/// stop of 0 less 1 is NCBI's 2^32 - 1); a subject row's below 2^32 have NCBI's `TSeqPos` as
/// their low 32 bits.
fn denseg_range(ds: &PairDenseg, row: usize) -> (u64, u64) {
    let numseg = ds.numseg();
    let with_letters = |seg: &usize| ds.has_letters(seg * 2 + row);
    let first = (0..numseg).find(with_letters).expect("a row with letters");
    let last = (0..numseg)
        .rev()
        .find(with_letters)
        .expect("a row with letters");
    let (start_seg, stop_seg) = if ds.strands[row] == Strand::Minus {
        (last, first)
    } else {
        (first, last)
    };
    // (A row's starts with letters are from 0.)
    let start = ds.start(start_seg * 2 + row) as u64;
    let stop = (ds.start(stop_seg * 2 + row) as u64)
        .wrapping_add(u64::from(ds.lens()[stop_seg]))
        .wrapping_sub(1);
    (start, AlignRow::of(row).seq_pos(stop))
}

/// `CRange<TSeqPos>`'s empty range as `seq_range` gives it: from 4294967295 to 4294967294
/// (`GetEmptyFrom`, `GetEmptyToOpen` less 1), 64-bit as `denseg_range`'s; the HSP sorts and the
/// query cover read it (`hit_sort::master_range`, `hit_sort`'s `subject_sort_start`).
pub(crate) const EMPTY_RANGE: (u64, u64) = (u32::MAX as u64, u32::MAX as u64 - 1);

impl<'a> ReadAlign<'a> {
    /// The whole Seq-align `align` as the formatter reads it (a sub-alignment of discontinuous
    /// segments).
    fn of(align: V<'a>) -> Self {
        let (variant_idx, segs) = align.field(member::seq_align::SEGS).choice_index();
        Self::new(align, None, SegsVariant::from_index(variant_idx), segs)
    }

    /// `GetSeqRange` of `row` (`TSeqPos` from and to, 64-bit as `denseg_range`'s): a Std-seg
    /// Seq-align's (`std_range`), that of discontinuous segments (`disc_range`), else that of its
    /// Dense-seg (`seq_range`).
    pub(crate) fn row_range(&self, row: usize) -> Result<(u64, u64), ReadStop> {
        self.row_range_of(row, None)
    }

    /// `row_range` of `row`, where `ds` is this Seq-align's Dense-seg (`dense_seg`) when a reader
    /// has it already, so that a Dense-seg or Dense-diag Seq-align is not read twice; the range of
    /// a Std-seg or of discontinuous segments reads the Seq-align as stored, not `ds`.
    pub(crate) fn row_range_of(
        &self,
        row: usize,
        ds: Option<&PairDenseg>,
    ) -> Result<(u64, u64), ReadStop> {
        match self.segs_variant {
            SegsVariant::Std => self.std_range(row),
            SegsVariant::Disc => self.disc_range(row),
            _ => Ok(match ds {
                Some(ds) => self.seq_range(ds, row),
                None => self.seq_range(&self.dense_seg(false)?, row),
            }),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:233-240
    // NCBI reference (598d8ae6): c++/include/util/range.hpp:289-300, 345-357
    /// `GetSeqRange` of `row` of discontinuous segments: the ranges of the sub-alignments in
    /// their order (`row_range` of each; those of a nested one's in turn) combined as
    /// `CRange::CombineWith` combines them (an empty one is skipped), the empty range
    /// (`EMPTY_RANGE`) where none has letters; the first exception of a sub-alignment leaves.
    /// (The nests are read from a list, not by a recursion as deep as they nest: the reader
    /// reads any depth.) 64-bit as `denseg_range`'s: the query row's end wraps in its `TSeqPos`
    /// (`AlignRow::seq_pos`), a subject row's is its true position.
    fn disc_range(&self, row: usize) -> Result<(u64, u64), ReadStop> {
        // The sub-alignments still to read, the next on top.
        let mut todo: Vec<V<'a>> = Vec::new();
        let push = |todo: &mut Vec<V<'a>>, segs: V<'a>| {
            let at = todo.len();
            todo.extend(segs.items());
            todo[at..].reverse();
        };
        push(&mut todo, self.segs_view());
        // `from` and `to_open` of the combined range, none while it is empty.
        let mut range: Option<(u64, u64)> = None;
        while let Some(sub) = todo.pop() {
            let sub = ReadAlign::of(sub);
            if sub.variant() == "disc" {
                push(&mut todo, sub.segs_view());
                continue;
            }
            let (from, to) = sub.row_range(row)?;
            let to_open = AlignRow::of(row).seq_pos(to.wrapping_add(1));
            if to_open > from {
                range = Some(match range {
                    Some((low, high)) => (low.min(from), high.max(to_open)),
                    None => (from, to_open),
                });
            }
        }
        Ok(match range {
            Some((from, to_open)) => (from, to_open - 1),
            None => EMPTY_RANGE,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:294-316
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:241-270
    /// `GetSeqStrand` of `row`: a Std-seg Seq-align's (`std_strand`, read after `row_range`),
    /// that of the first sub-alignment of discontinuous segments (of a nested one's first in
    /// turn; `front()` of an empty list reads memory the input does not decide), else the first
    /// segment's of its Dense-seg (`dense_seg`: plus where it has no strands).
    pub(crate) fn row_strand(&self, row: usize) -> Result<Strand, ReadStop> {
        let mut align = *self;
        while align.variant() == "disc" {
            let Some(first) = align.segs_view().item(0) else {
                return Err(Stop::Undefined(
                    "the first segment of the empty list of a Seq-align's discontinuous segments",
                )
                .into());
            };
            align = ReadAlign::of(first);
        }
        match align.variant() {
            "std" => align.std_strand(row),
            _ => Ok(align.dense_seg(false)?.strands[row]),
        }
    }
}

impl ReadAlign<'_> {
    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230
    /// `GetSeqRange` of `row` of a Std-seg Seq-align (its Std-segs: the piece's, else every one):
    /// the row's intervals and points combined (`CRange::CombineWith`, which skips an empty
    /// range). NCBI's exceptions: a Seq-id of the row other than the first Std-seg's (by
    /// `CSeq_id::Compare`; where the first Std-seg's location of the row is no interval or point,
    /// the row's Seq-id stays unset and the next interval's differs), a row past a Std-seg's
    /// locations, a Std-seg of other locations than the Seq-align's `dim`, no letters. The
    /// positions are 64-bit (`seq_pos`): an interval's end past 2^32 - 1 is its true position.
    pub(crate) fn std_range(&self, row: usize) -> Result<(u64, u64), ReadStop> {
        let exception = |line: u32, kind: &'static str, message: &'static str| -> ReadStop {
            Stop::Exception(seq_align_exception(line, kind, message)).into()
        };
        // The Seq-align's `dim` (a piece's Seq-align, made by `PrepareBlastUngappedSeqalign`, has
        // none: showalign.cpp:3169-3178).
        let dim = match self.piece {
            Some(_) => None,
            None => self
                .align_value()
                .get(member::seq_align::DIM)
                .map(|dim| dim.int()),
        };
        // `from` and `to_open` of the combined range, none while it is empty.
        let mut range: Option<(u64, u64)> = None;
        let mut seq_id: Option<&ParsedSeqId> = None;
        for (seg_i, seg) in self.std_segs().into_iter().enumerate() {
            let mut row_i = 0usize;
            for loc in seg.field(member::std_seg::LOC).items() {
                if row_i == row {
                    let (variant, value) = loc.choice();
                    let place = match variant {
                        "int" => Some((
                            value.field(member::seq_interval::ID).seq_id(),
                            seq_pos(value.field(member::seq_interval::FROM))?,
                            seq_pos(value.field(member::seq_interval::TO))?,
                            186,
                        )),
                        "pnt" => {
                            let point = seq_pos(value.field(member::seq_point::POINT))?;
                            Some((
                                value.field(member::seq_point::ID).seq_id(),
                                point,
                                point,
                                201,
                            ))
                        }
                        _ => None,
                    };
                    if let Some((id, from, to, line)) = place {
                        if seg_i == 0 {
                            seq_id = Some(id);
                        } else if seq_id.is_none_or(|kept| compare(kept, id) != Sic::Yes) {
                            return Err(exception(
                                line,
                                "CSeqalignException::eInvalidRowNumber",
                                "CSeq_align::GetSeqRange(): Row seqids not consistent. Cannot \
                                 determine range.",
                            ));
                        }
                        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:153-160, :294-316
                        // (`to` is below 2^63, `seq_pos`; the query row's end wraps in its
                        // `TSeqPos`, a `to` of 2^32 - 1 there giving NCBI's empty range. A
                        // subject interval `(0, 2^32 - 1)` is also NCBI's empty 0-length BLASTX
                        // HSP at position 0 (`write_empty_rows`), where `std_to_denseg` computes
                        // `row_len = 0`.)
                        let to_open = if from == 0 && to == u64::from(u32::MAX) {
                            0
                        } else {
                            AlignRow::of(row).seq_pos(to + 1)
                        };
                        if to_open > from {
                            range = Some(match range {
                                Some((low, high)) => (low.min(from), high.max(to_open)),
                                None => (from, to_open),
                            });
                        }
                    }
                }
                row_i += 1;
            }
            if row >= row_i {
                return Err(exception(
                    215,
                    "CSeqalignException::eInvalidRowNumber",
                    "CSeq_align::GetSeqRange(): Invalid row number",
                ));
            }
            if dim.is_some_and(|dim| i64::try_from(row_i).ok() != Some(dim)) {
                return Err(exception(
                    220,
                    "CSeqalignException::eInvalidAlignment",
                    "CSeq_align::GetSeqRange(): loc.size is inconsistent with dim",
                ));
            }
        }
        match range {
            Some((from, to_open)) => Ok((from, to_open - 1)),
            None => Err(Stop::Exception(row_range_exception(RowRangeError::Empty)).into()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:294-314
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_loc.cpp:882-912
    /// `GetSeqStrand` of `row` of a Std-seg Seq-align: `CSeq_loc::GetStrand` of the first
    /// Std-seg's location of the row (an interval's or a point's strand, unknown where it has none
    /// or the location is empty or null; `strand` reads values other than plus and minus as
    /// neither). Other locations, which no BLAST search writes, are refused. The caller has read
    /// `std_range` of a row at least as high (the location exists).
    pub(crate) fn std_strand(&self, row: usize) -> Result<Strand, ReadStop> {
        let segs = self.std_segs();
        let Some(loc) = segs
            .first()
            .and_then(|seg| seg.field(member::std_seg::LOC).items().nth(row))
        else {
            return Err(ReadStop::Unsupported(
                "a Std-seg without a location of the row",
            ));
        };
        let (variant, value) = loc.choice();
        Ok(match variant {
            "int" => value
                .get(member::seq_interval::STRAND)
                .map_or(Strand::Unknown, |s| strand(s.int())),
            "pnt" => value
                .get(member::seq_point::STRAND)
                .map_or(Strand::Unknown, |s| strand(s.int())),
            "empty" | "null" => Strand::Unknown,
            _ => {
                return Err(ReadStop::Unsupported(
                    "a Std-seg location other than an interval, a point or an empty location",
                ))
            }
        })
    }

    /// `GetSeqRange` of `row` of the Dense-seg or Dense-diag Seq-align whose Dense-seg is `ds`
    /// (`dense_seg` of this one): a Dense-seg's (`denseg_range`), or the combined ranges of its
    /// Dense-diags (each from its start to its start plus its length less 1,
    /// `CRange::CombineWith`), 64-bit as `denseg_range`'s (a diagonal past 2^32 - 1 is its true
    /// range); none is NCBI's empty `TSeqPos` range.
    pub(crate) fn seq_range(&self, ds: &PairDenseg, row: usize) -> (u64, u64) {
        if self.segs_variant == SegsVariant::Denseg {
            return denseg_range(ds, row);
        }
        let mut range: Option<(u64, u64)> = None;
        for (seg, &len) in ds.lens().iter().enumerate() {
            // (A Dense-diag's starts are from 0: `Storage::UnsignedPosition`.)
            let from = ds.start(seg * 2 + row) as u64;
            let to_open = AlignRow::of(row).seq_pos(from.wrapping_add(u64::from(len)));
            if to_open <= from {
                continue;
            }
            range = Some(match range {
                Some((low, high_open)) => (low.min(from), high_open.max(to_open)),
                None => (from, to_open),
            });
        }
        match range {
            Some((from, to_open)) => (from, to_open.wrapping_sub(1)),
            None => (u64::from(u32::MAX), u64::from(u32::MAX) - 1),
        }
    }
}

#[cfg(test)]
#[path = "seqalign_read_tests.rs"]
mod tests;
