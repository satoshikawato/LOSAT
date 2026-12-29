//! The letters of an alignment's rows as NCBI's reports read and compare them: the query's
//! letters (`QueryLetters`: a FASTA record's, or the Bioseq's of a PSSM query), how a query row's
//! lower case reads (`QueryCase`), the positives of two rows (`display_positives`), the
//! columns whose `-` is a residue (`stored_gap_columns`, `shown_gap_columns`), the letters that
//! a row shows of a subject's holder (`shown_subject_row`, `shown_subject_letter`), and a row's
//! letters as the text of the reports (`row_text`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2520-2521
//! NCBI's reports read the letters of every row from its Bioseq and compare them as they are; a
//! mask lowers a letter only where outfmt 0 prints the row. A FASTA record's Bioseq holds its
//! letters in upper case (NCBI's reader keeps the lower case as a mask, fasta.cpp:945-949), and
//! the rows of LOSAT's hit records may carry those masks in lower case (`HspMasks::lower_row`,
//! as the library API hands them out), so the reports compare the capitals of such a row
//! (`QueryCase::Masked`). The Bioseq of a PSSM query (`-in_pssm`) holds iupacaa letters
//! as the file has them, in lower case too (`pssm_search::PsiSearch::bioseq_letters`), which the
//! search reads as their capitals; its rows show no mask (NCBI's PSSM search sets no filtered
//! regions: `CPsiBlastImpl::Run`, psiblast_impl.cpp:150), so the reports compare its letters as
//! they are (`QueryCase::Bioseq`). A subject's Bioseq always holds upper case (a database's
//! NCBIstdaa letters, or a FASTA record's), and its rows' lower case is a mask.

use crate::common::GapEditOp;
use crate::config::ScoringMatrix;

/// Columns (0-based) of an alignment row as runs, each its first column and its count, in
/// increasing order and apart (a run that would start where the one before ends extends it): the
/// columns whose `-` is a residue (`pairwise::PairwiseHit::query_stored_gaps`,
/// `subject_stored_gaps`). A row past the end of its record's letters shows them as at most one
/// run per segment (adjacent filled segments make one run;
/// `query_anchored::aln_vec::AlnMap::whole_aln_row`), which `contains` searches in `log2` of the
/// runs, not of the columns. Held as one pointer, null without a run (every row of a record
/// without a stored gap that its Seq-align keeps within the record): a hit that holds two moves
/// and drops them as two words, and a row without a run allocates nothing.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[allow(clippy::box_collection)] // the box keeps the runs one pointer in every moved hit
pub struct ColumnRuns(Option<Box<Vec<(u32, u32)>>>);

impl ColumnRuns {
    /// No column.
    pub const fn new() -> Self {
        ColumnRuns(None)
    }

    /// The runs, in order (none where `ColumnRuns(None)`; a held list is never empty).
    #[inline]
    fn runs(&self) -> &[(u32, u32)] {
        self.0.as_deref().map(Vec::as_slice).unwrap_or_default()
    }

    /// Whether the runs hold no column.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.0.is_none()
    }

    /// Adds the `count` columns from `first` on, after the columns held.
    #[inline]
    pub fn push_run(&mut self, first: u32, count: u32) {
        if count == 0 {
            return;
        }
        let runs = self.0.get_or_insert_with(Box::default);
        match runs.last_mut() {
            Some((start, len)) if start.checked_add(*len) == Some(first) => *len += count,
            last => {
                debug_assert!(
                    last.is_none_or(
                        |&mut (start, len)| u64::from(start) + u64::from(len) <= u64::from(first)
                    ),
                    "runs in increasing order"
                );
                runs.push((first, count));
            }
        }
    }

    /// Adds the column `column`, after the columns held.
    #[inline]
    pub fn push(&mut self, column: u32) {
        self.push_run(column, 1);
    }

    /// Whether `column` is one of the runs' columns.
    #[inline]
    pub fn contains(&self, column: u32) -> bool {
        let runs = self.runs();
        let after = runs.partition_point(|&(first, _)| first <= column);
        after
            .checked_sub(1)
            .is_some_and(|run| column - runs[run].0 < runs[run].1)
    }

    /// The columns, in order.
    pub fn columns(&self) -> impl Iterator<Item = u32> + '_ {
        self.runs()
            .iter()
            .flat_map(|&(first, count)| first..first + count)
    }
}

impl FromIterator<u32> for ColumnRuns {
    /// The runs of columns given in increasing order.
    fn from_iter<I: IntoIterator<Item = u32>>(columns: I) -> Self {
        let mut runs = ColumnRuns::new();
        for column in columns {
            runs.push(column);
        }
        runs
    }
}

/// How the reports compare the letters of a query row (`QueryLetters::case`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum QueryCase {
    /// A record's row: a lower-case letter is a mask on the capital of the Bioseq, which NCBI
    /// compares.
    #[default]
    Masked,
    /// The letters of a PSSM query's Bioseq as they are (`PsiSearch::bioseq_letters`), without
    /// masks: NCBI compares a lower-case letter as it is, so it is identical to no subject letter
    /// and scores -1000 in the display matrix (`protein_display_score`).
    Bioseq,
}

impl QueryCase {
    /// The letter of the query's Bioseq that NCBI compares for each row letter, by byte: a loop
    /// over a row's letters takes the table once and looks each letter up, with no test of the
    /// case per letter.
    #[inline(always)]
    pub(crate) fn compared_letters(self) -> &'static [u8; 256] {
        match self {
            Self::Masked => &MASKED_COMPARED,
            Self::Bioseq => &BIOSEQ_COMPARED,
        }
    }
}

/// The table of [`QueryCase::compared_letters`]: each byte, in upper case where `upper`.
const fn compared_table(upper: bool) -> [u8; 256] {
    let mut table = [0u8; 256];
    let mut byte = 0;
    while byte < 256 {
        table[byte] = if upper {
            (byte as u8).to_ascii_uppercase()
        } else {
            byte as u8
        };
        byte += 1;
    }
    table
}

/// `QueryCase::Masked`'s letters: the capital of each lower-case letter.
static MASKED_COMPARED: [u8; 256] = compared_table(true);
/// `QueryCase::Bioseq`'s letters: each as it is.
static BIOSEQ_COMPARED: [u8; 256] = compared_table(false);

/// A query's letters as the reports read them: its Bioseq's (`CSeqVector` in Iupac coding), which
/// are a FASTA record's letters in upper case, a PSSM query's record letters (the capitals, `*`,
/// and `-` for the gap residue), or that PSSM query's Bioseq letters where they are not its
/// record's (`bioseq`: lower-case iupacaa, `PsiSearch::bioseq_letters`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct QueryLetters<'a> {
    record: &'a [u8],
    bioseq: Option<&'a [u8]>,
}

impl<'a> QueryLetters<'a> {
    /// The letters of a query whose record holds `record` and whose Bioseq, where its letters are
    /// not the record's, `bioseq` (at least as long: deltablast's query of a `-query_loc` range
    /// reads its record's, `blast_engine::psi_round::pssm_round_args`).
    pub(crate) fn new(record: &'a [u8], bioseq: Option<&'a [u8]>) -> Self {
        Self { record, bioseq }
    }

    /// The Bioseq's letter at `position` (0-based), `None` past the end.
    #[inline]
    pub(crate) fn get(self, position: usize) -> Option<u8> {
        match self.bioseq {
            Some(bioseq) => bioseq.get(position).copied(),
            None => self.record.get(position).map(u8::to_ascii_uppercase),
        }
    }

    /// Whether the reports count an alignment of these letters on other letters than the search
    /// read: the Bioseq's (`bioseq`), or a record's gap residue (`-` of a PSSM query, which the
    /// search scores by its column and the rows show as the letter of a gap, identical to a gap
    /// of the other row). A FASTA record holds no `-` (NCBI's reader drops it).
    pub(crate) fn shows_other_letters(self) -> bool {
        self.bioseq.is_some() || self.record.contains(&b'-')
    }

    /// How the reports compare the letters of a row made of these letters.
    pub(crate) fn case(self) -> QueryCase {
        if self.bioseq.is_some() {
            QueryCase::Bioseq
        } else {
            QueryCase::Masked
        }
    }
}

/// The sequence of an alignment that a row shows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RowSide {
    Query,
    Subject,
}

impl RowSide {
    /// Whether a column of the operation `op` holds a residue of this side's sequence: a
    /// substitution's does, a deletion is a gap in the query, an insertion a gap in the subject.
    #[inline]
    pub(crate) fn reads(self, op: &GapEditOp) -> bool {
        matches!(
            (self, op),
            (_, GapEditOp::Sub(_))
                | (Self::Query, GapEditOp::Ins(_))
                | (Self::Subject, GapEditOp::Del(_))
        )
    }

    /// The residues of this side's sequence that an alignment of the operations `ops` reads, one
    /// for each column that holds one (`reads`): a row that starts at `start` reads the positions
    /// `start..start + residues` and no other.
    #[inline]
    pub(crate) fn residues(self, ops: &[GapEditOp]) -> usize {
        ops.iter()
            .filter(|op| self.reads(op))
            .map(|op| op.num() as usize)
            .sum()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:198-248
    /// The segments of the Dense-seg of an alignment of the operations `ops` where this side's
    /// row has letters (`reads`), in the order of the rows' columns: each one's first column and
    /// its columns. NCBI makes one segment of each operation, whose start on a side is the gap
    /// value where that side has no residue. `reversed`: the rows are shown reversed (a BLASTN
    /// HSP of the query's minus strand, whose operations run on the query's context), so the
    /// last operation's columns come first.
    pub(crate) fn letter_segments(
        self,
        ops: &[GapEditOp],
        reversed: bool,
    ) -> impl Iterator<Item = (u32, u32)> + '_ {
        let forward = (!reversed).then(|| ops.iter()).into_iter().flatten();
        let backward = reversed.then(|| ops.iter().rev()).into_iter().flatten();
        let mut column = 0u32;
        forward.chain(backward).filter_map(move |op| {
            let first = column;
            column += op.num();
            self.reads(op).then_some((first, op.num()))
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:278-299
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
/// The columns (0-based, as runs) of the row `letters` where it shows the gap character `-` in
/// a segment of `segments` (each one's first column and its columns, in the row's order) where
/// the row has letters: residues that the row shows as `-` (`PairwiseHit::query_stored_gaps`,
/// `subject_stored_gaps`; BLASTN's search keeps none there and asks for them only of a row that it
/// read past its letters' end, `blastn::pairwise::PastEnd`, or whose letters hold `-`,
/// `blastn::x_subject_store::SubjectLetters::gap_letters`, `blastn::pairwise`'s
/// `query_row_gap_letters`).
/// That is a PSSM query's gap residue, a database protein's stored gap, a database nucleotide's
/// ambiguity run of NCBI4na 0, or a position that the Bioseq read for the row does not hold:
/// `GetWholeAlnSeqString` fills the rest of a segment past the Bioseq's end with the gap character
/// (a found record shorter than the Seq-align's row, a shorter holder, a BLASTN HSP past its
/// query's end; on the minus strand a segment that reaches past the end is `-` in every column, so
/// also at positions before the end, [`seq_string_range`]).
/// `x_FillLocList` places a mask by the Seq-align's map, where these columns are residues of the
/// row (`query_anchored::shown_residue`). The segments are those of the map (blast_formatter's
/// `stored_gap_columns`) or of the HSP's edit script (`RowSide::letter_segments`, BLASTN's
/// search); a segment is cut at the row's end.
pub(crate) fn shown_gap_columns(
    letters: &[u8],
    segments: impl IntoIterator<Item = (u32, u32)>,
) -> ColumnRuns {
    if !letters.contains(&b'-') {
        return ColumnRuns::new();
    }
    let mut columns = ColumnRuns::new();
    for (start, len) in segments {
        let start = (start as usize).min(letters.len());
        let end = start.saturating_add(len as usize).min(letters.len());
        let segment = &letters[start..end];
        if !segment.contains(&b'-') {
            continue;
        }
        for (at, _) in segment
            .iter()
            .enumerate()
            .filter(|&(_, &letter)| letter == b'-')
        {
            columns.push((start + at) as u32);
        }
    }
    columns
}

/// The columns (0-based) of the rows of an alignment, whose operations are `ops`, where the
/// letter of `side` is a gap character: a residue `gap` of `sequence`, whose residues the
/// alignment reads from `start` (0-based) on (`pairwise::PairwiseHit::query_stored_gaps`,
/// `subject_stored_gaps`). Empty without such a residue. A row's end gaps are read from the edit
/// script (`serial::seqalign::row_end_gaps`), where such a residue is a letter.
pub(crate) fn stored_gap_columns(
    sequence: &[u8],
    gap: u8,
    start: usize,
    ops: &[GapEditOp],
    side: RowSide,
) -> ColumnRuns {
    let end = start.saturating_add(side.residues(ops)).min(sequence.len());
    if !sequence
        .get(start..end)
        .is_some_and(|range| range.contains(&gap))
    {
        return ColumnRuns::new();
    }
    let mut columns = ColumnRuns::new();
    let (mut column, mut index) = (0u32, start);
    for op in ops {
        let reads = side.reads(op);
        for _ in 0..op.num() {
            if reads {
                if sequence.get(index) == Some(&gap) {
                    columns.push(column);
                }
                index += 1;
            }
            column += 1;
        }
    }
    columns
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2154
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1794-1798
/// The positives of the rows `query` and `subject` (identities included), as NCBI counts them
/// on the Bioseqs' letters before a mask lowers any (`QueryCase`: the query's letters as `case`
/// reads them, the subject's capitals).
pub(crate) fn display_positives(
    query: &[u8],
    subject: &[u8],
    matrix: ScoringMatrix,
    case: QueryCase,
) -> usize {
    let compared = case.compared_letters();
    query
        .iter()
        .zip(subject)
        .filter(|&(&q, &s)| {
            let q = compared[usize::from(q)];
            let s = s.to_ascii_uppercase();
            q == s || crate::utils::matrix::protein_display_score(matrix, q, s) > 0
        })
        .count()
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
// NCBI reference (598d8ae6): c++/include/objmgr/seq_vector_ci.hpp:517-525
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-644
/// The plus-strand letter range `from..end` that `CAlnVec::GetSeqString` reads from a sequence
/// vector of `size` letters on `minus`: on the plus strand `GetSeqData(from, to + 1)` up to
/// `size`; on the minus strand `GetSeqData(size - to - 1, size - from)` in unsigned `TSeqPos`
/// (widened to 64 bits for subjects of 2^32 letters or more), which wraps past `size` and returns
/// none whenever `to >= size`. A segment of length 0 reads `from` to `from - 1`: `to + 1` wraps
/// to `from`, so it reads none on either strand.
pub(crate) fn seq_string_range(size: u64, minus: bool, from: u64, to: u64) -> Option<(u64, u64)> {
    if minus && to >= size {
        return None;
    }
    let end = to.wrapping_add(1).min(size);
    (from < end).then_some((from, end))
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:280-313
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-644
/// The row rebuilder of line DBID hr-2: the letters that NCBI's rows show of a subject whose
/// Seq-align id gives another database sequence's Bioseq (the holder,
/// `shown_bioseq::ShownBioseq`), by plus-strand position from `start` (0-based) on, over the
/// positions that an alignment of the operations `ops` reads of the subject (`RowSide::Subject`),
/// from the holder's letters `holder` (plus strand); `ops` read the subject's plus strand upward.
/// A segment of NCBI's Dense-seg is a run of one operation. On the plus strand a position past
/// the holder's end shows `gap`: the sequence vector stops at the holder's end, and the row fills
/// the rest of the segment with the gap character. On the minus strand (`minus`) a segment whose
/// last position is at or past the holder's end shows `gap` in every column: NCBI reads it from
/// the holder's length less its positions in unsigned arithmetic, whose start then wraps, so the
/// segment reads nothing: each segment reads what NCBI's `GetSeqString` reads of it
/// ([`seq_string_range`], which the query-anchored rows of `query_anchored::aln_vec` read too).
/// The counts that the reports make from the rows follow (`display_positives`, the recounts of
/// the programs).
pub(crate) fn shown_subject_row(
    holder: &[u8],
    start: usize,
    ops: &[GapEditOp],
    minus: bool,
    gap: u8,
) -> Vec<u8> {
    let size = holder.len() as u64;
    let mut row = Vec::new();
    // One segment, the subject's positions `first..at` (plus strand), onto the row.
    let mut push = |first: usize, at: usize| {
        if at <= first {
            return;
        }
        let to = (at - 1) as u64;
        let from = first as u64;
        let read = row.len();
        if let Some((from, end)) = seq_string_range(size, minus, from, to) {
            row.extend_from_slice(&holder[from as usize..end as usize]);
        }
        row.resize(read + (at - first), gap);
    };
    // The subject's segments upward: a run of one operation is one segment.
    let (mut first, mut at) = (start, start);
    let mut previous = None;
    for op in ops {
        let kind = std::mem::discriminant(op);
        if previous != Some(kind) {
            push(first, at);
            first = at;
        }
        if RowSide::Subject.reads(op) {
            at += op.num() as usize;
        }
        previous = Some(kind);
    }
    push(first, at);
    row
}

/// The letter that a plus-strand row shows of a subject at `position` (0-based) of the letters
/// `holder` of its Bioseq ([`shown_subject_row`]'s plus-strand rule): the letter, or past the end
/// of a holder shorter than the subject's aligned range, `gap`. A protein row reads its subject
/// letter by letter through this (BLASTX's rows; BLASTP's rebuild the whole holder,
/// `blastp::blast_engine::report_prep::HeldLetters`); a subject's own letters always reach the
/// row's end.
#[inline]
pub(crate) fn shown_subject_letter(holder: &[u8], position: usize, gap: u8) -> u8 {
    holder.get(position).copied().unwrap_or(gap)
}

// No NCBI counterpart: a row becomes its `String` in its own buffer, with no copy and no
// second allocation (`tblastx::report::displayed_counts` says why that counts on LOSAT Web).
/// The letters of a displayed row (`pairwise::PairwiseHit::query_seq`, `subject_seq`) as the text
/// that the reports show, `String::from_utf8_lossy`'s: in the row's own buffer where its letters
/// are UTF-8, so that a row is not copied. A row's letters are ASCII but for bytes that a
/// Bioseq's data give as they are (IUPACna, IUPACaa or NCBIeaa data that blast_formatter reads)
/// or that no letter maps (an NCBIstdaa code past the alphabet reads as 255); a row with a byte
/// that is not UTF-8 is the lossy text.
pub(crate) fn row_text(letters: Vec<u8>) -> String {
    String::from_utf8(letters)
        .unwrap_or_else(|error| String::from_utf8_lossy(error.as_bytes()).into_owned())
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2120-2154
/// [`display_positives`] with any leading or trailing end gaps of `ops` (`serial::seqalign::row_end_gaps`)
/// read as NCBI's end character, a space (`b' '`), rather than `-`: where a row's letters end in
/// `-` (a PHI-BLAST HSP past the end of its query) facing an end gap on the other row (a `-subject`
/// alignment truncated by `s_RemapToSubjectLoc`), `-` and ` ` are neither identical nor positive.
#[inline]
pub(crate) fn display_positives_with_ops(
    query: &[u8],
    subject: &[u8],
    ops: &[GapEditOp],
    matrix: ScoringMatrix,
    case: QueryCase,
) -> usize {
    if !super::serial::seqalign::has_any_end_gaps(ops) {
        return display_positives(query, subject, matrix, case);
    }
    display_positives_end_gaps(query, subject, ops, matrix, case)
}

#[cold]
#[inline(never)]
fn display_positives_end_gaps(
    query: &[u8],
    subject: &[u8],
    ops: &[GapEditOp],
    matrix: ScoringMatrix,
    case: QueryCase,
) -> usize {
    use super::serial::seqalign::{ops_span_len, row_end_gaps, AlignRow};
    let q_span = row_end_gaps(ops, AlignRow::Query).span(ops_span_len(ops, query.len()));
    let s_span = row_end_gaps(ops, AlignRow::Subject).span(ops_span_len(ops, subject.len()));
    let compared = case.compared_letters();
    query
        .iter()
        .zip(subject)
        .enumerate()
        .filter(|&(col, (&q, &s))| {
            let q = if col < q_span.0 || col >= q_span.1 {
                b' '
            } else {
                compared[usize::from(q)]
            };
            let s = if col < s_span.0 || col >= s_span.1 {
                b' '
            } else {
                s.to_ascii_uppercase()
            };
            q == s || crate::utils::matrix::protein_display_score(matrix, q, s) > 0
        })
        .count()
}

#[cfg(test)]
#[path = "row_letters_tests.rs"]
mod tests;
