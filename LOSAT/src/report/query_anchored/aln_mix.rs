//! NCBI's `CAlnMix` (`objtools/alnmgr`) for the flags of the query-anchored reports: `Add` with
//! `fPreserveRows` or `fForceTranslation` (`super::AddFlags`), `Merge` with `fMinGap`,
//! `fQuerySeqMergeOnly` and `fFillUnalignedRegions` (showalign.cpp:2058-2083, cited at
//! `super::write_section`), on Dense-segs of two rows. The result is
//! the merged Dense-seg of `x_CreateDenseg`.
//!
//! Ported: `CAlnMixSequences::Add` (alnseq.cpp:105-196), `CAlnMixMatches::Add` (alnmatch.cpp:
//! 97-275), `CAlnMixMerger::x_Merge` (alnmerger.cpp:101-830), `x_SecondRowFits` up to its
//! `fQuerySeqMergeOnly` return (:835-860), `BuildRows` (alnseq.cpp:266-283), `Build`
//! (alnsegments.cpp:58-280), `x_MinimizeGaps` (:438-523), `FillUnalignedRegions` (:286-338) and
//! `x_CreateDenseg` (alnmerger.cpp:1156-1266).
//!
//! Row 0 of a Dense-seg is the section's query in the search programs; blast_formatter's
//! Seq-aligns of queries given as locations may have another sequence there (`super::Hsp::query`),
//! which the mix tells apart by its Bioseq as NCBI's scope does (`Mix::identify`), with the
//! refseq choice, the later passes and the stop of `x_Merge` for a mix without a single refseq
//! (`Mix::merge`).
//!
//! Not ported, because these flags never reach them: `fTruncateOverlaps` (the planes and the rest
//! of `x_SecondRowFits`), `fAllowTranslocation`, `fGapJoin` (`x_ConsolidateGaps`), `fCalcScore`,
//! `fSortSeqsByScore` and `fSortInputByScore` (the chain scores), `fRemoveLeadTrailGaps`, and the
//! scope-less identification by Seq-id.
//!
//! One Bioseq on both rows (line RG T3c fix 1). A subject that is the query's own Bioseq
//! (`Hsps::set_query_bioseq`: one record read as the query and as a subject under
//! `-parse_deflines`; in BLASTX, a database sequence whose Seq-id names the query's record) is,
//! with `fPreserveRows` (BLASTP, BLASTN, TBLASTN, and BLASTX of a plus query frame or of length 0),
//! the query's `m_AnotherRow`: a sequence of its own. With `fForceTranslation` (TBLASTX, and BLASTX
//! of a minus query frame with letters, `fNegativeStrand`: `super::AddFlags::of`) `Add` makes no
//! other row, so the HSP's two rows are the query's one `CAlnMixSeq` (`Mix::add`): no sequence is
//! then in every Dense-seg as often as the mix has Dense-segs (no single refseq, `Mix::merge`), the
//! record's subject positions are placed on the query's own row or, from the second such HSP on, on
//! its extra rows (`Mix::merge_match`), and the rows after the first of that sequence are shown as
//! the subject (`Mix::create_denseg`). A merge that NCBI's code stops with an exception
//! (`CAlnException`, which `DisplaySeqalign` does not catch) is `MixError::NcbiThrows`, with NCBI's
//! exception (`X_MERGE_START_ITERATOR`, `BUILD_INFINITE_LOOP`).
//!
//! Such a TBLASTX merge can also take a segment length below zero (`MixError::NcbiWrapsLength`,
//! line WQA item D63-sh1, #2271). The query's row holds the starts of one frame, the group's: every
//! match is placed on it at its query start, the cuts step by whole letters, and the walk of the
//! record's subject positions on it, of any frame, either meets a start that is there or throws
//! (`X_MERGE_START_ITERATOR`). But where that walk meets a start it puts the HSP's segment in the
//! place of the one there (alnmerger.cpp:753-771), whose length may differ, so the row can hold a
//! segment that reaches past the row's next start. A later match that walks over it finds that
//! start behind its own position, by whole letters: a distance `d` that 3 divides. NCBI's length
//! there is (2^32 - `d`) / 3, rounded down, which takes the walk to 1 position before that start
//! (2^32 leaves 1), and each later turn makes a segment of 1 / 3 = 0 letters at that place
//! (alnmerger.cpp:656-686): NCBI never ends. (Only `d` with the remainder 1 would land on the start
//! and go on, which takes a row with starts of two frames.) So the report is refused.
//!
//! A query whose Bioseq is not a protein (line PS, PS15b-2 fix 1): the PSSM query of the molecule
//! `other` of psiblast, whose Dense-segs are those of a protein query and protein subjects, is a
//! nucleotide sequence to the mix (`m_IsAA` is `IsProtein`), so its rows have the width 3 and the
//! subjects' 1 (`Mix::merge`): each match goes to the query's row of its start modulo 3
//! (`x_SetSeqFrame`), where it covers three positions for each of its letters. Two matches of one
//! HSP whose spans meet on such a row put the HSP's subject row twice on a segment
//! (`X_MERGE_START_ITERATOR`), and segments shared by HSPs on two such rows can follow each other
//! in two orders (`BUILD_INFINITE_LOOP`): `MixError::NcbiThrows`. A match of the query's letters
//! alone (a gap in the subject) whose start modulo 3 is a frame where no match of two rows opened a
//! row of the query opens a row whose first match has no second row, and NCBI writes through that
//! null row (`MixError::NcbiNullSecondRow`). The matches of two rows come first (`SortByScore`), so
//! where one of them throws, that exception is NCBI's end; `Build` comes after `x_Merge`, and where
//! a segment's start on a row lies behind that row's walk at its end, NCBI reads past the end of
//! the row's starts (`MixError::NcbiReadsPastEnd`); a match whose walk on its query row finds the
//! next start before its own position takes a length below zero (`MixError::NcbiWrapsLength`).
//! A row of the width 3 can hold starts of two frames: `x_SetSeqFrame` sends a match to the first
//! row of its frame, and where that row is another HSP's, the walk on along the extra rows to one
//! of its own HSP (`x_SecondRowFits`, or the search for the proper row of `fQuerySeqMergeOnly`)
//! takes no account of that row's frame. There a match whose start lies 1 or 2
//! positions after the start of a segment cuts that segment after 0 letters, and where the cut's
//! writes drop the segment's last reference NCBI frees it (`MixError::NcbiFreesSegment`); the
//! start iterators that NCBI's cuts and walks step on such a row can name another segment's start
//! (`Mix::split_rows`, `Mix::merge_match`), which this merge copies. A cut of 0 letters at a
//! row's last start stores the row's `end()` as the new segment's start iterator there; NCBI's
//! merge goes on with it (its `Build` only compares it), as this one does, and a later read or
//! step of that `end()`, a step back from a row's first start, or the walk of a match's second
//! row that passes its first row's last start (where an earlier join of a second row's walk,
//! alnmerger.cpp:769, left one segment at two starts of the first row and a cut of that segment
//! was written through its start iterator at the other start), leaves the row's starts
//! (`MixError::NcbiStepsOffStarts`); a walk that meets a start 1 or 2 positions ahead makes a
//! segment of 0 letters, stays where it is, and never ends (`MixError::NcbiRunsWithoutEnd`; line
//! RG-KB item aln-mix).
//! `super::write_unreadable_section` reproduces `NcbiThrows` (`NcbiException::into_io_error`, exit
//! 255) and refuses the undefined-behavior, crash, freed, length-wrap, endless, and off-starts
//! ends. A
//! blast_formatter archive's query row of the other molecule than its subjects (a nucleotide query
//! row of a BLASTP section, its rows of the width 3 and the subjects' 1; a protein query row of a
//! BLASTN section, its rows of the width 1 and the subjects' 3) mixes the widths in the same way
//! and reaches the same ends, where one row's letters stand alone (a gap in the other row);
//! `super::refuse_other_row_merge` refuses them before the object's first byte. A subject's
//! Bioseq that NCBI's scope finds of the other molecule than the program's subjects
//! (`Hsps::found_other_subject`: a search's query found in a subject's place, line RG item X7-3,
//! or a blast_formatter archive's database or query Bioseq) gives its rows its own molecule
//! (`Mix::identify`), so its section can reach the same ends; `super::merge_stop` refuses them
//! before the report's first byte, with the writer's text (`super::write_section`), but NCBI's
//! exception, with which `super::write_section` ends the report (`MergeStop::Throws`), and a
//! crash beside the query's own Bioseq, NCBI's abort (`MergeStop::Aborts`), whose callers refuse
//! the run with the abort's text.
//!
//! Strands and widths (lines RG T3b and T3c). A row's strand is set where it gets its first start.
//! The query's (the refseq of the first pass) is plus with `fPreserveRows`
//! (`fNegativeStrand` is not in `m_MergeFlags`: no merge flag has it) and, with `fForceTranslation`, the
//! sign of its strand score (the sum of its matches' lengths, negative on the minus strand), so a
//! BLASTX or TBLASTX query of a minus frame has a minus-strand row. A subject's row takes the
//! query's strand, or the other where the HSP's strands differ (`m_StrandsDiffer`), so the merge's
//! branches for rows of the other strand run. A nucleotide sequence translated against proteins
//! (BLASTX's query, TBLASTN's subjects, TBLASTX's both: `m_ContainsAA` and `m_ContainsNA` are set, or
//! `fForceTranslation`) has rows of width 3 in their frames (`x_SetSeqFrame`). With
//! `fForceTranslation` an HSP whose strand on a sequence differs from the sequence's strand score
//! so far is left out (`CAlnMixMatches::Add` throws, `Mix::add`).

use std::collections::{BTreeMap, BTreeSet};
use std::num::{NonZeroU32, NonZeroU64};
use std::ops::{Bound, ControlFlow};

use super::{AddFlags, Denseg, Hsps, SeqKey, DENSEG_GAP};
use crate::core::subject_pos::WidePositions;
use crate::ncbi_exception::{NcbiException, ThrowSite};

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:787-794 (cited at
// `Mix::merge_match`)
// NCBI BLAST+ 2.17.0 reports it as `Error: NCBI C++ Exception:\n    T0 "<build
// tree>/src/objtools/alnmgr/alnmerger.cpp", line 790: Error: (CAlnException::eMergeFailure)
// ncbi::objects::CAlnMixMerger::x_Merge() - CAlnMixMerger::x_Merge(): Internal error: Start
// iterator already exists for seq2.` (exit 255; the review of line RG T3c fix 1, `T/t3/review2_t3c/
// probes/buf/file.err`).
/// Where `x_Merge` throws when the walk of a match's second row creates a start whose segment
/// already has that row's start iterator (`Mix::merge_match`).
const X_MERGE_START_ITERATOR: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnmerger.cpp",
    line: 790,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixMerger::x_Merge"),
};

/// The message of `X_MERGE_START_ITERATOR`.
const X_MERGE_START_ITERATOR_MESSAGE: &str =
    "CAlnMixMerger::x_Merge(): Internal error: Start iterator already exists for seq2.";

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:162-169 (cited at
// `Mix::build`)
// NCBI BLAST+ 2.17.0 reports it at line 168, in `ncbi::objects::CAlnMixSegments::Build()` (exit
// 255; the review of line RG T3c fix 1, case `mg0.sx.f1` of `T/t3/review2_t3c/cases_mg.tsv`).
/// Where `Build` throws when the segments on the left of a refseq segment lead back to a segment
/// already on its stack (`Mix::build`).
const BUILD_INFINITE_LOOP: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnsegments.cpp",
    line: 168,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixSegments::Build"),
};

/// The message of `BUILD_INFINITE_LOOP`.
const BUILD_INFINITE_LOOP_MESSAGE: &str =
    "CAlnMixSegments::Build(): Internal error: Infinite loop detected.";

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:349-376 (cited at
// `Mix::merge_match`)
// NCBI BLAST+ 2.17.0 reports it at line 372, in `ncbi::objects::CAlnMixMerger::x_Merge()` (exit
// 255; line PS, PS15b-2 fix 1, `PS/tmp/fix15b2_t0/t2a_s1.1.err`: psiblast `-in_pssm` of the
// molecule `other`).
/// Where `x_Merge` throws when no row of a subject's chain is the row of the Dense-seg of a match
/// of a later pass (`Mix::merge_match`), as for a BLASTN `-db` alignment whose query row starts
/// below 0 and has no query-row match in the first pass (line RG-X1bq).
const X_MERGE_PROPER_ROW: ThrowSite = ThrowSite {
    file: "src/objtools/alnmgr/alnmerger.cpp",
    line: 372,
    kind: "CAlnException::eMergeFailure",
    function: Some("ncbi::objects::CAlnMixMerger::x_Merge"),
};

/// The message of `X_MERGE_PROPER_ROW`.
const X_MERGE_PROPER_ROW_MESSAGE: &str = "CAlnMixMerger::x_Merge(): Proper row not found for the \
     match. Cannot use fQuerySeqMergeOnly?";

/// An index into `Mix::seqs` (a `CAlnMixSeq`).
type SeqIx = usize;
/// An index into `Mix::segs` (a `CAlnMixSegment`).
type SegIx = usize;
/// A `CAlnMixStarts` iterator as the key it points to; `None` is `end()`.
type It = Option<u64>;

/// A `SeqIx` or an index into `Mix::matches` as a match or a sequence keeps it: 32 bits, stored
/// as the index plus one so that `Option<Ix>` takes 4 bytes as well. The merge holds a few per
/// match (`MixMatch`, `MixSeq::match_list`), so their width is the merge's memory (with usize
/// indices a match was 64 bytes and a place of a list 16).
///
/// 32 bits hold every index of a section: a match is one of its HSPs' segments
/// (`super::Hsps::segments`, 20 bytes each) and takes 40 bytes of its own, a sequence 120, and a
/// list holds a match at most twice, so 2^32 matches, sequences or places of a list would need
/// over 100 GiB of the section's state first; NCBI's own indices of the mix's rows and Dense-segs
/// are `int` (`m_DsIdx`, `m_SeqIdx`, `m_RowIdx`, alnseq.hpp:161-164, alnmatch.hpp:181). `narrow`
/// stops loudly where one would not fit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Ix(NonZeroU32);

impl Ix {
    fn new(index: usize) -> Self {
        Self(NonZeroU32::MIN.saturating_add(narrow(index)))
    }

    fn get(self) -> usize {
        (self.0.get() - 1) as usize
    }
}

/// `index` in 32 bits, below `u32::MAX` (the bound at `Ix`).
fn narrow(index: usize) -> u32 {
    u32::try_from(index)
        .ok()
        .filter(|&index| index < u32::MAX)
        .expect("an index of a section's merge fits 32 bits (the bound at `Ix`)")
}

/// Why the merge stops.
#[derive(Debug)]
pub(crate) enum MixError {
    /// An internal error: a state that NCBI's code reaches only with input that a BLAST search
    /// does not make (each named where it is raised).
    Internal(&'static str),
    /// NCBI aborts: `BuildRows` left out a row that a segment holds, and `FillUnalignedRegions`
    /// indexes its vectors with that row's `m_RowIdx` of -1 (`Mix::fill_unaligned_regions`).
    /// Only the query's own Bioseq gets there (`Mix::place`); the caller refuses the section.
    NcbiAborts,
    /// NCBI's merge throws `CAlnException` (`eMergeFailure`: this exception), which
    /// `DisplaySeqalign` does not catch (only `Add` is in its `try`, showalign.cpp:2060-2083, quoted
    /// at `super::write_section`): the exception leaves the formatter before the section's first
    /// byte, and the application's `CATCH_ALL` ends the run with `Error: NCBI C++ Exception` (exit
    /// 255). Only the query's own Bioseq gets there, added with `fForceTranslation` (TBLASTX,
    /// and BLASTX of a minus query frame with letters; `Mix::merge_match`, `Mix::build`) or as the
    /// `m_AnotherRow` of a BLASTX query of a plus frame (a database
    /// sequence whose Seq-id names the query's record, line RG-KB item 12g), and a query read at
    /// the width 3 whose letters are a protein's (module doc); `super::write_section` and
    /// `super::write_unreadable_section` fail with it (`NcbiException::into_io_error`).
    NcbiThrows(NcbiException),
    /// NCBI frees a segment that it still reads, where a write into a row's map replaces the last
    /// `CRef` of a segment (a `CAlnMixStarts` holds its segments by `CRef`, `m_Segments` by raw
    /// pointer, alnsegments.hpp:67,80,89), in one of three places:
    /// - The merge's split (`Mix::place`): a match of length 0 (BLASTX's HSP of length 0,
    ///   `serial::seqalign::empty_row_segments`) that starts at the start of a longer segment of
    ///   its row, or inside one (whose split gives it that start), "splits" that segment at its own
    ///   length of 0. The new segment's start on each row of the old one is the old one's:
    ///   `seg` stored in `SetStarts()` at `start` replaces the `CRef` in that row's map, and on a row of the
    ///   first row's strand (every row of such a segment of a BLASTX section) nothing else holds
    ///   the old segment, so the replacement on its last row frees it while `ITERATE` still walks
    ///   its `m_StartIts` (alnmerger.cpp:598-614; `Mix::split_rows` counts the `CRef`s).
    /// - The look back's split (`Mix::place`): a match whose start on a row of the width 3 lies 1
    ///   or 2 positions after the start of a segment of that row (a start of another frame, which
    ///   only a section that mixes the widths puts on one row, module doc) cuts that segment after
    ///   0 of its letters, so each row's write of the new segment at its start iterator's position
    ///   plus 0 replaces the `CRef` there. Where the write of a row drops the old segment's last
    ///   `CRef` (each start iterator names the segment's own start and every row is of the first
    ///   row's strand; a start iterator that names another segment's start leaves it held,
    ///   `Mix::split_rows`), NCBI frees it while `ITERATE` still walks its `m_StartIts`
    ///   (alnmerger.cpp:533-563; official NCBI BLAST+ 2.17.0 ended with SIGSEGV in our runs,
    ///   fixture rows `alnmix_n458_1` and `alnmix_n209_1` of line RG-KB item aln-mix, where LOSAT
    ///   panicked or ran until it was out of memory before).
    /// - `FillUnalignedRegions` (`Mix::fill_unaligned_regions`): the fill after a segment of
    ///   length 0 of a row starts at that segment's own start, so `seg` stored in
    ///   `row->SetStarts()` at `new_start` (alnsegments.cpp:323) replaces the row's `CRef` of it;
    ///   unless it is the last segment
    ///   that `x_Merge` created (`Mix::merge_seg`), the only other `CRef` that such a segment has
    ///   there (`Mix::held`), it is freed while `m_Segments` still lists it, and `x_CreateDenseg`
    ///   reads it (alnmerger.cpp:1196-1210).
    ///
    /// A read of freed memory (SIGSEGV in our runs). The program refuses the report before its
    /// first byte (PD-LOSAT-NCBI-DEFECTS rule 3, `super::section_frees`).
    NcbiFreesSegment,
    /// NCBI writes through a null pointer: the first match placed on a row has no second row, and
    /// `x_Merge` stores the match's Dense-seg into that row's `m_DsIdx` (`fQuerySeqMergeOnly`,
    /// `Mix::place`), so official NCBI BLAST+ 2.17.0 ends with SIGSEGV. Only a section that mixes
    /// the widths gets there (`Mix::merge`: a PSSM query of the molecule `other`, an
    /// archive's query row of the other molecule, a subject's Bioseq found of the other molecule,
    /// module doc): a match of one row's letters alone (a gap in the other row) whose start modulo
    /// 3 on the row of the width 3 is a frame where no match of two rows opened a row, so
    /// `x_SetSeqFrame` gives it a new row (module doc). `super::write_unreadable_section`,
    /// `super::refuse_other_row_merge` and, for a found subject, `super::merge_stop` refuse the
    /// report there.
    NcbiNullSecondRow,
    /// NCBI reads past the end of a row's starts: `Build` meets a segment of its stack whose start
    /// on a row is not that row's `current`, and `current` has passed the row's last start (it is
    /// `end()`), so the segment it pushes is read from the end of the row's map, which holds no
    /// segment (`Mix::build`). Taking a reference to it finds no valid reference count, and
    /// official NCBI BLAST+ 2.17.0 stops with `CObjectException` (`eCorrupted`, "CObject is
    /// corrupted", exit 255; line PS, PS15b-2 fix 1: `PS/tmp/fix15b2_dz` case z147, whose throw
    /// gdb caught in `CAlnMixSegments::Build`, `PS/tmp/fix15b2_z147/gdb.out`). Only a section that
    /// mixes the widths gets there (module doc); `super::write_unreadable_section`,
    /// `super::refuse_other_row_merge` and, for a found subject, `super::merge_stop` refuse the
    /// report there.
    NcbiReadsPastEnd,
    /// NCBI computes a segment's length below zero: the walk of a match over the starts of its
    /// first row (`Mix::place`, a new segment before `start_i`) finds `start_i` before its own
    /// position, and the new segment's length, the unsigned distance from the walk's position to
    /// `start_i`'s start in letters of the row, wraps to near 2^32 / width1. With the widths 3 and 1, NCBI then goes on from 0, 1 or 2 positions before
    /// `start_i` by the wrap's remainder: where that is not `start_i`'s own start, each later turn
    /// of the walk stores a segment of length 0 there and never moves (NCBI runs forever), else it
    /// goes on with lengths near 2^32. Neither is a checkable result, so it is an NCBI failure
    /// (found by the random HSP sets of `super::tests_ps15b2`). Two kinds of sections get there
    /// (module doc): one that mixes the widths, and TBLASTX's with the query's own Bioseq, where
    /// the distance is of whole letters and NCBI runs forever (fixture row
    /// `db.sh1ids.tblastx.own.s4.f1`). `super::write_unreadable_section`,
    /// `super::refuse_other_row_merge` and, for a found subject or the query's own Bioseq,
    /// `super::merge_stop` refuse the report there.
    NcbiWrapsLength,
    /// NCBI's walk of a match over the starts of its first row (`Mix::place`, a new segment before
    /// `start_i`) never ends: `start_i` lies 1 or 2 positions after the walk's position on a row
    /// of the width 3 (a start of another frame, which only a section that mixes the widths puts
    /// on one row, module doc), so the new segment holds 0 letters and the walk does not move.
    /// Each later turn stores another segment of length 0 at the same position, whose write frees
    /// the one before, so NCBI runs at the same memory without end (official NCBI BLAST+ 2.17.0
    /// did not end in our runs, line RG-KB item aln-mix, where LOSAT's merge took memory until
    /// it failed). `super::write_unreadable_section`, `super::refuse_other_row_merge` and, for a
    /// found subject, `super::merge_stop` refuse the report there.
    NcbiRunsWithoutEnd,
    /// NCBI's merge reads or steps an iterator outside a row's starts, undefined behavior:
    /// - a read or step of a segment's start iterator that is the row's `end()`. A cut of 0
    ///   letters at a row's last start stores it, where the step of `tmp_start_i` past that start
    ///   becomes the new segment's start iterator on that row (alnmerger.cpp:544,608,
    ///   `Mix::split_rows`): the look back's cut on a row of the width 3 with starts of two frames
    ///   (module doc), or the split at a match of length 0 of a segment that also has a row of the
    ///   other strand (which keeps the old segment held). Storing it is defined, and NCBI's merge
    ///   goes on with it as this one does: the release build's `Build` only compares it with the
    ///   row's `current` (alnsegments.cpp:135; the reads at :137-138 are under `#if _DEBUG`), so a
    ///   section whose merge then ends at one of NCBI's exceptions, a free, a length below zero or
    ///   a walk without end ends there (fixture row `alnmix_off36_1` of line RG-KB item aln-mix:
    ///   `BUILD_INFINITE_LOOP`). The reads are those of a later cut (`tmp_start_i->first`,
    ///   alnmerger.cpp:541,552,604,615), of the join of a second row's walk, which writes the
    ///   segment through each row's start iterator (alnmerger.cpp:769), of `MinimizeGaps`
    ///   (alnsegments.cpp:510), of `FillUnalignedRegions` (alnsegments.cpp:305) and of
    ///   `x_CreateDenseg` (alnmerger.cpp:1208); the step is `Build`'s step forward of a
    ///   plus-strand row's `current` that the stored `end()` let pass (alnsegments.cpp:217);
    /// - the walk of a match's second row whose `start2_i` lags behind its position at the row's
    ///   first start, where the step back of `start2_i` goes before `begin()` (alnmerger.cpp:784,
    ///   `Mix::merge_match`);
    /// - the same walk where an earlier join of a second row's walk (alnmerger.cpp:769) left one
    ///   segment at two starts of the first row and a cut of that segment was written through its
    ///   start iterator at the other start, so the segments from the match's start to the row's
    ///   last start hold fewer letters than the match: `start_i` passes the first row's last start
    ///   before the walk ends, and the next turn reads the segment of that row's `end()`
    ///   (`start_i->second`, alnmerger.cpp:757 or 780, `Mix::merge_match`).
    ///
    /// Undefined behavior is no checkable result (PD-LOSAT-NCBI-DEFECTS rule 3, #1958's read past
    /// a row's starts). `super::write_unreadable_section`, `super::refuse_other_row_merge` and,
    /// for a found subject, `super::merge_stop` refuse the report there.
    NcbiStepsOffStarts,
}

/// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnseq.hpp:139-185
/// `m_Score` and `m_ChainScore` sort and check nothing under these flags.
struct MixSeq {
    /// `m_BioseqHandle`: the sequence (`x_IdentifyAlnMixSeq`).
    key: SeqKey,
    /// `m_PositiveStrand`.
    positive_strand: bool,
    /// `m_Width`: 3 for a nucleotide sequence translated against proteins, else 1.
    width: u32,
    /// `m_IsAA`: whether the sequence's Bioseq is a protein (`Mix::identify`); false for the
    /// query's `m_AnotherRow` and the rows that `x_Merge` makes.
    is_aa: bool,
    /// `m_StrandScore`: the lengths of the sequence's matches added so far, negative on the minus
    /// strand (`Mix::add`).
    strand_score: i64,
    /// `m_Frame`: the frame (`start % 3`) of a row of width 3 (`x_SetSeqFrame`), -1 until set.
    frame: i32,
    /// `m_DsCnt`: the Dense-segs that hold the sequence.
    ds_cnt: u32,
    seq_idx: i32,
    child_idx: i32,
    row_idx: i32,
    /// `m_DsIdx`: the Dense-seg whose subject row this row is (`fQuerySeqMergeOnly`).
    ds_idx: u32,
    extra_row: Option<Ix>,
    /// `m_AnotherRow`: the sequence's row of another Dense-seg row (`fPreserveRows`, `Mix::add`).
    another_row: Option<Ix>,
    ref_by: Option<Ix>,
    /// `m_MatchList`: the matches of other refseqs that hold this sequence, in the order they
    /// were added; an erased match leaves `None` in its place, so that the place each match
    /// keeps (`MixMatch::slots`, NCBI's `m_MatchIter1` and `m_MatchIter2`) stays valid.
    match_list: Vec<Option<Ix>>,
    /// The matches of `match_list` that are not erased (`m_MatchList.empty()` is `live == 0`).
    live: u32,
    /// `m_Starts`: the sequence's 64-bit positions, each the start of a segment (`SegIx` stored
    /// as `u32` so each `BTreeMap` leaf node stays the same size as `BTreeMap<u32, usize>`).
    starts: BTreeMap<u64, u32>,
    /// `m_Starts.current` (`Build`).
    current: PackedIt,
}

/// An `It` in 8 bytes (`MixSeq::current`, `MixSegment::start_its`): its key plus one, `end()` as
/// `None`. An `It` of the 64-bit starts takes 16, which would take `MixSeq` past the 120 bytes of
/// its 32-bit starts and a start iterator of `MixSegment` past the 16 bytes of its row and
/// position. No start is `u64::MAX` (a subject position is a `SubjectPos`, below 2^63; a query
/// position is a `TSeqPos`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct PackedIt(Option<NonZeroU64>);

impl PackedIt {
    #[inline]
    fn of(it: It) -> Self {
        Self(it.map(|key| {
            key.checked_add(1)
                .and_then(NonZeroU64::new)
                .expect("a start below u64::MAX")
        }))
    }

    #[inline]
    fn get(self) -> It {
        self.0.map(|stored| stored.get() - 1)
    }

    /// The start that a segment's start iterator names, read where NCBI dereferences it
    /// (`it->first`, `it->second`): the row's `end()` there, which a cut of 0 letters at the row's
    /// last start stores (`Mix::split_rows`), is undefined behavior
    /// (`MixError::NcbiStepsOffStarts`).
    #[inline]
    fn start(self) -> Result<u64, MixError> {
        self.get().ok_or(MixError::NcbiStepsOffStarts)
    }
}

impl MixSeq {
    fn new(key: SeqKey) -> Self {
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:353-375 (`CAlnMixSeq()`:
        // `m_DsCnt`, `m_StrandScore`, `m_ExtraRow`, `m_DsIdx` and `m_ChildIdx` start at 0,
        // `m_SeqIdx`, `m_RowIdx` and `m_Frame` at -1, `m_PositiveStrand` as true, `m_Width` at 1,
        // `m_IsAA` as false)
        Self {
            key,
            positive_strand: true,
            width: 1,
            is_aa: false,
            strand_score: 0,
            frame: -1,
            ds_cnt: 0,
            seq_idx: -1,
            child_idx: 0,
            row_idx: -1,
            ds_idx: 0,
            extra_row: None,
            another_row: None,
            ref_by: None,
            match_list: Vec::new(),
            live: 0,
            starts: BTreeMap::new(),
            current: PackedIt(None),
        }
    }
}

/// `CAlnMixMatch`: one segment of an input Dense-seg (`CAlnMixMatches::Add`). Its starts are
/// stored by `subject_pos::narrow` (`Mix::store_start`; one that 32 bits do not hold in
/// `Mix::wide_match_starts`): a query row's start is NCBI's `TSeqPos`, a subject row's its value.
#[derive(Clone, Copy)]
struct MixMatch {
    seq1: Ix,
    start1: u32,
    /// `m_AlnSeq2`, null for a segment of one row.
    seq2: Option<Ix>,
    start2: u32,
    len: u32,
    ds_idx: u32,
    score: i32,
    /// `m_StrandsDiffer`: the HSP's rows are on different strands (a match of two rows).
    strands_differ: bool,
    /// The places of the match in the `match_list` of `seq1` and of `seq2` (`m_MatchIter1`,
    /// `m_MatchIter2`), set where a pass that it does not belong to adds it there.
    slots: [u32; 2],
}

/// `CAlnMixSegment`: `m_StartIts` keyed as `SSeqComp` orders it, by the row's
/// `(m_SeqIdx, m_ChildIdx)` (alnsegments.hpp:99-106), each with its row and its iterator: the
/// 64-bit position it points to, or the row's `end()`, which a cut of 0 letters at the row's last
/// start stores as NCBI does (`Mix::split_rows`).
struct MixSegment {
    len: u32,
    start_its: BTreeMap<(i32, i32), (SeqIx, PackedIt)>,
}

/// The state of one `CAlnMix` (its sequences, matches and merger).
struct Mix {
    seqs: Vec<MixSeq>,
    /// `CAlnMixSequences::m_Seqs`, in order.
    order: Vec<SeqIx>,
    /// `m_BioseqHandles`.
    by_key: BTreeMap<SeqKey, SeqIx>,
    matches: Vec<MixMatch>,
    /// The starts of `matches` that 32 bits do not hold (`Mix::store_start`; empty for every
    /// ordinary input).
    wide_match_starts: WidePositions,
    segs: Vec<MixSegment>,
    /// `m_DsCnt`.
    ds_cnt: u32,
    /// `m_ExtraRows`: the rows that `x_Merge` made for the HSPs of a subject after its first.
    extra_rows: Vec<SeqIx>,
    /// `m_Rows` (`BuildRows`).
    rows: Vec<SeqIx>,
    /// `m_Segments` (`Build`).
    segments: Vec<SegIx>,
    /// The widths of the query's and of the subjects' rows in the HSPs' Dense-segs, which `Add`
    /// gives the sequences (`m_Width`) before `x_Merge` (`Mix::merge`).
    query_width: u32,
    subject_width: u32,
    /// Whether the HSPs are TBLASTX's (`super::Hsps::translate_nuc_to_nuc`), whose Dense-segs
    /// have no widths until `x_ExtendDSWithWidths` sets them (`Mix::add`).
    translate_nuc_to_nuc: bool,
    /// `m_ContainsAA` and `m_ContainsNA`: whether a sequence that `Mix::identify` added is a
    /// protein, and whether one is not.
    contains_aa: bool,
    contains_na: bool,
    /// `m_AlnMixMatches->m_AddFlags`: the flags of the last `Add`, which the merge reads (all the
    /// Dense-segs of a frame group are added with one flag).
    add_flags: AddFlags,
    /// The subject that is the query's own Bioseq (`super::Hsps::set_query_bioseq`).
    query_bioseq: Option<u32>,
    /// The own subject of each Dense-seg that `m_DsCnt` counts (`super::Hsps::copy`), by its
    /// `m_DsIdx` less 1; empty where each is its Bioseq's subject.
    copies: Vec<u32>,
    /// `m_SingleRefseq` (`Mix::merge`).
    single_refseq: bool,
    /// `m_IndependentDSs` (`Mix::merge`): more than one Dense-seg and no sequence in two of them.
    independent_dss: bool,
    /// `x_Merge`'s `seg`, a `CRef` of `CAlnMixSegment` (alnmerger.cpp:161): the segment that the merge
    /// created last (`Mix::merge_segment`), which that `CRef` holds until `x_CreateDenseg` has
    /// returned (alnmerger.cpp:822-830, cited at `Mix::held`).
    merge_seg: Option<SegIx>,
}

/// The first key of `map` (`begin()`), `None` (`end()`) when it is empty.
fn begin(map: &BTreeMap<u64, u32>) -> It {
    map.keys().next().copied()
}

/// Moves `it` on by one (`it` is not `end()`): the first key past it.
#[inline]
fn next(map: &BTreeMap<u64, u32>, it: It) -> It {
    let key = it?;
    map.range((Bound::Excluded(key), Bound::Unbounded))
        .next()
        .map(|(&key, _)| key)
}

/// The last key of `map` (`--end()`), `None` when it is empty.
fn last(map: &BTreeMap<u64, u32>) -> It {
    map.keys().next_back().copied()
}

/// `--it` (`it` is not `begin()`): from `end()` the last key.
#[inline]
fn prev(map: &BTreeMap<u64, u32>, it: It) -> It {
    match it {
        None => map.keys().next_back().copied(),
        Some(key) => map.range(..key).next_back().map(|(&key, _)| key),
    }
}

/// `lower_bound(key)`.
#[inline]
fn lower_bound(map: &BTreeMap<u64, u32>, key: u64) -> It {
    map.range(key..).next().map(|(&key, _)| key)
}

/// `len * width`: the positions that `len` letters of a row of `width` span. NCBI's `TSeqPos`
/// arithmetic, in the 64 bits of a row's positions (a subject's are `SubjectPos` wide).
fn span(len: u32, width: u32) -> u64 {
    u64::from(len) * u64::from(width)
}

/// `span / width`: the letters of a row of `width` in `span` positions that lie inside one
/// segment (fewer than its `u32` length).
fn letters_in(span: u64, width: u32) -> u32 {
    (span / u64::from(width)) as u32
}

impl Mix {
    /// A new `CAlnMixSegment` of length `len`. The arena keeps every segment; NCBI frees one when
    /// its last `CRef` goes (`Mix::held`).
    fn new_segment(&mut self, len: u32) -> SegIx {
        self.segs.push(MixSegment {
            len,
            start_its: BTreeMap::new(),
        });
        let seg = self.segs.len() - 1;
        assert!(u32::try_from(seg).is_ok(), "segment count exceeds u32::MAX");
        seg
    }

    /// The new `CAlnMixSegment` that `x_Merge` gives to `seg` (alnmerger.cpp:492, 528, 589, 654, cited at
    /// `Mix::place`): a new segment, which `seg` now holds (`merge_seg`).
    fn merge_segment(&mut self, len: u32) -> SegIx {
        let seg = self.new_segment(len);
        self.merge_seg = Some(seg);
        seg
    }

    /// Whether a `CRef` still holds `seg` after a write replaced one in a row's map: a cut's write
    /// inside `x_Merge` (`Mix::split_rows`) or `FillUnalignedRegions`' after it. The holders are
    /// the maps of the rows (`CAlnMixStarts`, a `map<TSeqPos, CRef<CAlnMixSegment> >`) of every
    /// sequence (`m_Seqs` and `m_ExtraRows` keep them all to the end of the merge), and
    /// `x_Merge`'s `seg` (alnmerger.cpp:161), which is alive until `x_CreateDenseg` has returned.
    /// Nothing else holds a segment at either point: `m_Segments` and `m_StartIts` hold raw
    /// pointers and map iterators (alnsegments.hpp:67,80,106,119); in `x_Merge` the join's
    /// `tmp_seg` (alnmerger.cpp:762) lives only inside the join of a second row's walk, where no
    /// cut runs; and the `CRef`s of `Build` (`gapped_segs`, `seg_stack`, `seg_set`) and
    /// `x_MinimizeGaps` (`seg`, `len_map`, `new_segs`) are locals that went with their functions
    /// before the fill (alnsegments.cpp:69,111-113,442-448).
    ///
    /// The replaced row's own map can hold it too, at another start: where a run of
    /// `x_MinimizeGaps` ends at a segment that shares a row with an earlier one of the run, each
    /// new segment is bound at the starts of both on that row (alnsegments.cpp:478-480,526, quoted
    /// at `minimize_gaps`), and a later fill can write at the earlier one, which frees nothing (a
    /// segment of letters: in `tests_x2g`, a subject row whose inserted letters lie on either side
    /// of a query letter that the subject lacks, an insertion next to a deletion). A segment of
    /// length 0 has no such second start where the fill replaces it: on the first row, whose
    /// segments `x_MinimizeGaps` never takes (alnsegments.cpp:254-256), it has one start (the
    /// merge's walk of a match's second row does not run for a length of 0, alnmerger.cpp:752),
    /// and the other rows of the first frame group hold segments of length 0 only, which
    /// `x_MinimizeGaps` makes into one segment per run that nothing of their rows follows, so no
    /// fill starts at one there. Only `seg` can keep a segment of length 0.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:161,822-830
    fn held(&self, seg: SegIx) -> bool {
        let seg_u32 = seg as u32;
        self.merge_seg == Some(seg)
            || self
                .seqs
                .iter()
                .any(|seq| seq.starts.values().any(|&held| held == seg_u32))
    }

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnsegments.hpp:108-115
    fn set_start_iterator(&mut self, seg: SegIx, seq: SeqIx, at: It) {
        let key = (self.seqs[seq].seq_idx, self.seqs[seq].child_idx);
        self.segs[seg]
            .start_its
            .insert(key, (seq, PackedIt::of(at)));
    }

    /// `x_IdentifyAlnMixSeq`: the sequence of `key`'s Bioseq, added to `m_Seqs` when new. A
    /// subject that is the query's own Bioseq (`query_bioseq`) is the query's sequence; every
    /// other key is a Bioseq of its own (the caller gives one key per Bioseq, `super::SeqKey`).
    /// A new sequence shows the key that found it first (its `m_SeqId`), and its Bioseq is a
    /// protein where `is_aa` (`m_IsAA`, which also sets `m_ContainsAA` or `m_ContainsNA`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:230-262
    /// NCBI reference (598d8ae6): c++/include/objmgr/bioseq_handle.hpp:860-863
    /// NCBI reference (598d8ae6): c++/include/objects/seq/Seq_inst.hpp:97-100
    /// `m_IsAA` is `IsProtein`, whether the Bioseq's molecule is `aa`: the molecule of the Bioseq
    /// that NCBI's scope finds for the Seq-id (`super::Hsp::query_protein`,
    /// `super::Hsp::subject_protein`), the program's but where the scope finds another: psiblast's
    /// or TBLASTN's PSSM query of the molecule `other`, a search's query found in a subject's place
    /// (`super::Hsps::found_other_subject`: TBLASTN's protein query, BLASTX's or RPSTBLASTN's
    /// nucleotide query, line RG item X7-3), and `blast_formatter`'s database or query Bioseq of
    /// the other kind (for a subject's or a query row's Seq-id).
    fn identify(&mut self, key: SeqKey, is_aa: bool) -> SeqIx {
        let bioseq = match (key, self.query_bioseq) {
            (SeqKey::Subject(subject), Some(own)) if subject == own => SeqKey::Query,
            _ => key,
        };
        if let Some(&seq) = self.by_key.get(&bioseq) {
            return seq;
        }
        self.seqs.push(MixSeq::new(key));
        let seq = self.seqs.len() - 1;
        self.by_key.insert(bioseq, seq);
        self.order.push(seq);
        self.seqs[seq].is_aa = is_aa;
        if is_aa {
            self.contains_aa = true;
        } else {
            self.contains_na = true;
        }
        seq
    }

    /// Whether `x_Merge` sets the sequences' widths and `x_CreateDenseg` the merged Dense-seg's:
    /// where the mix holds proteins and other sequences (`m_ContainsAA` and `m_ContainsNA`), or
    /// the HSPs were added with `fForceTranslation`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1230-1238
    fn sets_widths(&self) -> bool {
        (self.contains_aa && self.contains_na) || self.add_flags == AddFlags::ForceTranslation
    }

    /// The `fPreserveRows` part of `CAlnMixSequences::Add`: the row of `seq`'s chain
    /// (`m_AnotherRow`) that is row `row` of the Dense-seg added now, a new one at the chain's end
    /// (in `m_Seqs`, of the Dense-seg added now) where none is; `key` is the key of the Dense-seg's
    /// row, which the new row shows.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:176-202
    fn preserved_row(&mut self, mut seq: SeqIx, row: i32, key: SeqKey) -> SeqIx {
        if self.seqs[seq].row_idx == -1 {
            self.seqs[seq].row_idx = row;
            return seq;
        }
        while self.seqs[seq].row_idx != row {
            match self.seqs[seq].another_row {
                Some(another) => seq = another.get(),
                None => {
                    let mut another = MixSeq::new(key);
                    another.width = self.seqs[seq].width;
                    another.seq_idx = self.seqs[seq].seq_idx;
                    another.child_idx = self.seqs[seq].child_idx + 1;
                    another.ds_idx = self.ds_cnt;
                    another.row_idx = row;
                    self.seqs.push(another);
                    let another = self.seqs.len() - 1;
                    self.order.push(another);
                    self.seqs[seq].another_row = Some(Ix::new(another));
                    return another;
                }
            }
        }
        seq
    }

    /// Adds match `index` to the `match_list` of `seq` (at the end of `m_MatchList`) and
    /// returns its place there.
    fn push_match(&mut self, seq: SeqIx, index: usize) -> u32 {
        let list = &mut self.seqs[seq];
        let place = narrow(list.match_list.len());
        list.match_list.push(Some(Ix::new(index)));
        list.live += 1;
        place
    }

    /// `m_MatchList.erase` of the match at `slot` of `seq`'s list, where the list is not empty.
    fn erase_match(&mut self, seq: SeqIx, slot: u32) {
        let list = &mut self.seqs[seq];
        if list.live > 0
            && list
                .match_list
                .get_mut(slot as usize)
                .is_some_and(|at| at.take().is_some())
        {
            list.live -= 1;
        }
    }

    /// `pos`, start `k` (0: `start1`, 1: `start2`) of match `index`, as `MixMatch` stores it
    /// (`subject_pos::narrow`; one that 32 bits do not hold in `wide_match_starts`, at the cell
    /// `2 * index + k`). `match_starts` reads it back.
    #[inline]
    fn store_start(&mut self, index: usize, k: usize, pos: u64) -> u32 {
        self.wide_match_starts.encode(2 * index + k, pos)
    }

    /// The starts of match `index` (`matched`, as `add` stored them, `store_start`) in 64 bits.
    #[inline]
    fn match_starts(&self, index: usize, matched: &MixMatch) -> [u64; 2] {
        [
            self.wide_match_starts.decode(2 * index, matched.start1),
            self.wide_match_starts.decode(2 * index + 1, matched.start2),
        ]
    }

    /// `CAlnMix::Add` of `ds` with `fPreserveRows`: `CAlnMixSequences::Add` and `CAlnMixMatches::Add` of
    /// one HSP (`subject`, `segments`; row 0 is `Hsp::query`, the section's query in the search
    /// programs, row 1 the subject).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:105-208
    /// `strand1` and `strand2` are the rows' strands in the Dense-seg (`strands_exist` holds for
    /// BLAST's Dense-segs and `CreateDensegFromStdseg`'s): `Hsp::strands_differ` (a match of one row
    /// has `m_StrandsDiffer` false).
    ///
    /// Each row's sequence is its Bioseq (`identify`): a row 0 of another sequence than the
    /// section's query is keyed as the subject whose Bioseq it is (`SeqKey::Subject`), else as its
    /// own (`SeqKey::Row`). A subject that is the query's own Bioseq (`query_bioseq`) is the query's `CAlnMixSeq` in NCBI, so its row 1 takes
    /// the branch for `row_index` differing from `row`: an `m_AnotherRow` that is a sequence of its own in
    /// `m_Seqs` (as the subject's here) except for its `m_DsIdx`, which is the Dense-seg that made
    /// it, where another subject's is 0 until its first match (`x_SecondRowFits`): the first HSP
    /// added keeps the subject's first row, not the HSP of the longest segment.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:165-202
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:116-256
    ///
    /// With `fForceTranslation` (`flags`) the rows are not preserved (no `m_AnotherRow`), and each
    /// match of two rows first compares its strands with the strand scores of its sequences: a
    /// strand that differs from a sequence's score so far throws, which `DisplaySeqalign` catches
    /// and skips the Seq-align (showalign.cpp:2073-2076). The throw comes after the increment of `m_DsCnt` of the
    /// sequences and of the matches and after the matches of the Dense-seg's segments before it (a
    /// BLAST HSP's first segment holds both rows, so there are none): the Dense-seg still counts
    /// (`m_DsCnt`, the `m_DsIdx` of the later ones), its matches before the throw stay, and none of
    /// the throwing segment's scores are added. Returns whether the Dense-seg was added whole
    /// (false: left out).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:145-210
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2073-2076
    /// So a TBLASTX subject's HSP of the other strand than the subject's first HSP in the same query
    /// frame is not shown in formats 1 to 4, where the description table and outfmt 0 show it (a
    /// deterministic result of NCBI BLAST+ 2.17.0, written as it is: PD-LOSAT-NCBI-DEFECTS rule 2,
    /// DECISIONS T3-6). A BLASTX HSP of a minus query frame (`fNegativeStrand`) throws only
    /// after an HSP of the group whose translated query row has neither strand in its archive's
    /// Seq-align (`blast_formatter`'s input, `HspStrands::strandless_query`): that HSP is grouped
    /// under a minus frame but added as plus with `fPreserveRows`, so the query's strand score is
    /// positive when the minus HSP comes, and the minus HSP is left out (as NCBI BLAST+ 2.17.0
    /// leaves it out). In every other group the query is minus in every HSP and a protein row has
    /// no strand.
    ///
    /// A TBLASTX HSP of the query with its own Bioseq (`query_bioseq`, added with
    /// `fForceTranslation`): without `fPreserveRows` the loop that runs while `row_index` differs
    /// from `row` (in the code cited above) is not entered, so both rows are the query's
    /// `CAlnMixSeq` (`x_IdentifyAlnMixSeq` finds the one Bioseq handle): its `m_DsCnt` counts both
    /// rows, and the strand check reads its one strand score for both rows before either is added
    /// to it.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:132-143
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:176-225
    /// A TBLASTX Dense-seg has no widths, so `CAlnMix::Add` first extends it
    /// (`x_ExtendDSWithWidths`), which identifies both rows' sequences. Where one Bioseq is a
    /// protein and the other is not (`blast_formatter`'s input) it throws before `m_DsCnt` counts
    /// the Dense-seg, and the HSP is left out as above. Two proteins keep the Dense-seg's lengths,
    /// which count nucleotides: three for each residue of LOSAT's `segments`.
    fn add(&mut self, hsp: super::Hsp<'_>, flags: AddFlags) -> Result<bool, MixError> {
        let segments = hsp.segments;
        let preserve_rows = flags == AddFlags::PreserveRows;
        let mut len_unit = 1;
        if self.translate_nuc_to_nuc {
            if hsp.query_protein != hsp.subject_protein {
                self.identify(hsp.query, hsp.query_protein);
                self.identify(SeqKey::Subject(hsp.subject), hsp.subject_protein);
                return Ok(false);
            }
            if hsp.query_protein {
                len_unit = 3;
            }
        }
        self.ds_cnt += 1;
        self.add_flags = flags;
        let mut ds_seq = [0; 2];
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:357-376
        // (Each row's Bioseq gives the `m_IsAA` of the sequence that `identify` adds for it; an
        // `m_AnotherRow` (`preserved_row`) is a `CAlnMixSeq()`, whose `m_IsAA` is false, and adds
        // to neither `m_ContainsAA` nor `m_ContainsNA`.)
        let proteins = [hsp.query_protein, hsp.subject_protein];
        for (row, key) in [hsp.query, SeqKey::Subject(hsp.subject)]
            .into_iter()
            .enumerate()
        {
            let seq = self.identify(key, proteins[row]);
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:168-170
            // (The widths of `CreateDensegFromStdseg`'s Dense-seg of a TBLASTN or BLASTX HSP: 1 for
            // the protein row, 3 for the nucleotide row; of a TBLASTX HSP none, which
            // `x_ExtendDSWithWidths` sets to 3 for `fForceTranslation`, its lengths in residues;
            // `x_Merge` sets the same, alnmerger.cpp:138-145: 1 where `m_IsAA` is set, else 3. A Dense-seg of
            // two untranslated rows has none: 1. The width goes to the sequence of the row's
            // Bioseq, below.)
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:132-143
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:198-220
            let width = if row == 0 {
                self.query_width
            } else {
                self.subject_width
            };
            self.seqs[seq].width = width;
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:173-202
            // (The width goes to the Bioseq's own sequence before `fPreserveRows` walks to the row
            // of the Dense-seg's row index; a new `m_AnotherRow` takes that sequence's width.)
            let seq = if preserve_rows {
                self.preserved_row(seq, row as i32, key)
            } else {
                seq
            };
            self.seqs[seq].ds_cnt += 1;
            ds_seq[row] = seq;
        }
        let (minus1, minus2) = (hsp.strands.query_minus, hsp.strands.subject_minus);
        // Each start of a match as `MixMatch` stores it (`Mix::store_start`): a query row's start
        // is NCBI's `TSeqPos`, a subject row's its value (an escaped one from the HSP's side list,
        // `Hsp::subject_abs`).
        for (seg_offset, segment) in segments.iter().enumerate() {
            let len = segment.len * len_unit;
            let index = self.matches.len();
            match (segment.query, segment.subject) {
                (Some(start1), Some(start2)) => {
                    if !preserve_rows {
                        let mixed =
                            |score: i64, minus: bool| score > 0 && minus || score < 0 && !minus;
                        if mixed(self.seqs[ds_seq[0]].strand_score, minus1)
                            || mixed(self.seqs[ds_seq[1]].strand_score, minus2)
                        {
                            return Ok(false);
                        }
                    }
                    let signed = |minus: bool| {
                        if minus {
                            -i64::from(len)
                        } else {
                            i64::from(len)
                        }
                    };
                    self.seqs[ds_seq[0]].strand_score += signed(minus1);
                    self.seqs[ds_seq[1]].strand_score += signed(minus2);
                    let start1 = self.store_start(index, 0, u64::from(start1));
                    let start2 = self.store_start(index, 1, hsp.subject_abs(seg_offset, start2));
                    self.matches.push(MixMatch {
                        seq1: Ix::new(ds_seq[0]),
                        start1,
                        seq2: Some(Ix::new(ds_seq[1])),
                        start2,
                        len,
                        ds_idx: self.ds_cnt,
                        score: len as i32,
                        strands_differ: hsp.strands.differ(),
                        slots: [0; 2],
                    })
                }
                (Some(start1), None) => {
                    let start1 = self.store_start(index, 0, u64::from(start1));
                    self.matches.push(MixMatch {
                        seq1: Ix::new(ds_seq[0]),
                        start1,
                        seq2: None,
                        start2: 0,
                        len,
                        ds_idx: self.ds_cnt,
                        score: 0,
                        strands_differ: false,
                        slots: [0; 2],
                    })
                }
                (None, Some(start1)) => {
                    let start1 = self.store_start(index, 0, hsp.subject_abs(seg_offset, start1));
                    self.matches.push(MixMatch {
                        seq1: Ix::new(ds_seq[1]),
                        start1,
                        seq2: None,
                        start2: 0,
                        len,
                        ds_idx: self.ds_cnt,
                        score: 0,
                        strands_differ: false,
                        slots: [0; 2],
                    })
                }
                (None, None) => {}
            }
        }
        Ok(true)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:835-860
    /// `x_SecondRowFits` under `fQuerySeqMergeOnly` without `fTruncateOverlaps`: whether row
    /// `seq2` is the row of Dense-seg `ds_idx` (`eSecondRowFitsOk`; a row of none takes it),
    /// else `eForceSeparateRow`. The rest of the function (strand, frame and overlap checks)
    /// is not reached.
    fn second_row_fits(&mut self, seq2: SeqIx, ds_idx: u32) -> bool {
        let seq = &mut self.seqs[seq2];
        if seq.ds_idx != 0 {
            seq.ds_idx == ds_idx
        } else {
            seq.ds_idx = ds_idx;
            true
        }
    }

    /// The part of `x_Merge` that places a match of `len` at `start1` on the starts of `seq1`:
    /// its segment map is split where the match starts and ends, and a segment made for each
    /// stretch the map does not hold yet. Returns `lo_start_i`, the start of the first segment
    /// of the match (where the second row's walk starts).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:466-702
    /// The `else` branches of the two splits (a row of the other strand than `seq1`, whose letters
    /// run the other way: the first part of the segment is its end):
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:550-557 (the look back)
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:614-621 (the overlap loop)
    /// Returns `(lo_start_i, hi_start_i)`: the first and the last segment of the match on `seq1`,
    /// where the second row's walk starts (`hi_start_i` when the strands differ). The `m_DsIdx` of
    /// a segment is read only by the truncation (`fTruncateOverlaps`), which these flags leave out.
    ///
    /// The first match placed on `seq1` (the query's first, the longest segment of all, ties in
    /// the order of `Add`) sets the `m_DsIdx` of its second row `seq2` to its Dense-seg. For an
    /// ordinary subject that is the value `x_SecondRowFits` has just set. For a subject that is the
    /// query's own Bioseq, whose `m_AnotherRow` `Add` preset to the HSP added first, it is the
    /// HSP of that match when another HSP of the subject holds it: the match itself still goes to
    /// an extra row (`x_SecondRowFits` returned `eForceSeparateRow` before), the HSP's other
    /// segments then fit the `m_AnotherRow`, and the HSP added first goes to the next extra row.
    /// When that HSP has no other segment the `m_AnotherRow` keeps no start, which NCBI does not
    /// survive (`MixError::NcbiAborts`, raised by `fill_unaligned_regions`). A first match
    /// without a second row has NCBI write through a null `seq2` (`MixError::NcbiNullSecondRow`):
    /// the matches of one row come after those of two (score 0, `SortByScore`) and every row of a
    /// later pass has the starts of its Dense-seg's matches with the query. So a query read at the
    /// width 3 whose letters are a protein's makes one: its match of the query's letters alone
    /// opens a row of its own where no match of two rows has the frame of its start (each segment
    /// of a translated row has its HSP's frame). A match of the query's own Bioseq alone that
    /// comes to a row left without a start also gets here (`kb12h_tn_a700_db_1`); `merge_stop`
    /// maps that to `MergeStop::Aborts`, as NCBI's SIGSEGV ends the section.
    fn place(
        &mut self,
        seq1: SeqIx,
        seq2: Option<SeqIx>,
        start1: u64,
        matched: &MixMatch,
    ) -> Result<(It, It), MixError> {
        let len = matched.len;
        let width1 = self.seqs[seq1].width;
        let mut curr_len = len;
        let mut start_i: It = None;
        let mut lo_start_i: It;
        let mut hi_start_i: It = None;
        if self.seqs[seq1].starts.is_empty() {
            // alnmerger.cpp:483-489, cited above: the sign of the strand score with
            // `fForceTranslation`, else whether `m_MergeFlags` lacks `fNegativeStrand`, which no merge flag
            // here has (module doc).
            self.seqs[seq1].positive_strand = match self.add_flags {
                AddFlags::ForceTranslation => self.seqs[seq1].strand_score >= 0,
                AddFlags::PreserveRows => true,
            };
            let seg = self.merge_segment(len);
            self.seqs[seq1].starts.insert(start1, seg as u32);
            self.set_start_iterator(seg, seq1, Some(start1));
            lo_start_i = Some(start1);
            hi_start_i = Some(start1);
            // With `fQuerySeqMergeOnly` in `m_MergeFlags`, `seq2->m_DsIdx` is set from `match->m_DsIdx`
            // (alnmerger.cpp:499-501, cited above), also where `seq2` is null.
            let seq2 = seq2.ok_or(MixError::NcbiNullSecondRow)?;
            self.seqs[seq2].ds_idx = matched.ds_idx;
        } else {
            let starts = &self.seqs[seq1].starts;
            start_i = lower_bound(starts, start1);
            lo_start_i = start_i;
            if start_i.is_none_or(|key| start1 < key) && lo_start_i != begin(starts) {
                lo_start_i = prev(starts, lo_start_i);
            }
            if start_i != lo_start_i {
                let lo_key = lo_start_i.expect("a start before the match's");
                let prev_seg = self.seqs[seq1].starts[&lo_key] as usize;
                if lo_key + span(self.segs[prev_seg].len, width1) > start1 {
                    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:533-563
                    // A cut after 0 letters (`start1` 1 or 2 positions after `lo_key` on a row of
                    // the width 3) writes the new segment at each row's start of `prev_seg` plus
                    // 0, which can free it (`split_rows`).
                    let len1 = letters_in(start1 - lo_key, width1);
                    let len2 = self.segs[prev_seg].len - len1;
                    let seg = self.merge_segment(len2);
                    self.seqs[seq1].starts.insert(start1, seg as u32);
                    self.split_rows(seq1, prev_seg, seg, len1, len2)?;
                    self.segs[prev_seg].len = len1;
                    if start_i != begin(&self.seqs[seq1].starts) {
                        start_i = prev(&self.seqs[seq1].starts, start_i);
                    }
                }
                if lo_start_i.is_some() {
                    lo_start_i = next(&self.seqs[seq1].starts, lo_start_i);
                }
            }
        }
        let mut start = start1;
        while hi_start_i.is_none() {
            match start_i {
                Some(key) if key == start => {
                    let prev_seg = self.seqs[seq1].starts[&key] as usize;
                    let prev_len = self.segs[prev_seg].len;
                    if prev_len > curr_len {
                        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:584-639
                        // (A match of length 0 at a longer segment's start splits it at 0
                        // letters: each row's write of the new segment at its start of `prev_seg`
                        // plus 0, which can free it, `split_rows`.)
                        let len1 = prev_len - curr_len;
                        let seg = self.merge_segment(len1);
                        start += span(curr_len, width1);
                        self.segs[prev_seg].len = curr_len;
                        self.split_rows(seq1, prev_seg, seg, curr_len, len1)?;
                        hi_start_i = start_i;
                    } else if curr_len == prev_len {
                        hi_start_i = start_i;
                    } else {
                        start += span(prev_len, width1);
                        curr_len -= prev_len;
                        start_i = next(&self.seqs[seq1].starts, start_i);
                    }
                }
                _ => {
                    let seg = self.merge_segment(0);
                    self.seqs[seq1].starts.insert(start, seg as u32);
                    let starts = &self.seqs[seq1].starts;
                    let mut tmp_start_i = start_i;
                    if tmp_start_i != begin(starts) {
                        tmp_start_i = prev(starts, tmp_start_i);
                    }
                    let tmp_key = tmp_start_i.expect("the new start");
                    let seg_len = match start_i {
                        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:665-678
                        // (`start_i` before `start`: `MixError::NcbiWrapsLength`.)
                        Some(key) if key < start => return Err(MixError::NcbiWrapsLength),
                        Some(key) if start + span(curr_len, width1) > key => {
                            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:656-686
                            // `key` 1 or 2 positions after `start` on a row of the width 3: a new
                            // segment of 0 letters, and the walk stays where it is for good
                            // (`MixError::NcbiRunsWithoutEnd`).
                            match letters_in(key - start, width1) {
                                0 => return Err(MixError::NcbiRunsWithoutEnd),
                                seg_len => seg_len,
                            }
                        }
                        _ => {
                            // `hi_start_i` takes `start_i` and steps back by one unless it is
                            // the first start: the new start, which is before `start_i`.
                            hi_start_i = Some(tmp_key);
                            curr_len
                        }
                    };
                    self.set_start_iterator(seg, seq1, Some(tmp_key));
                    self.segs[seg].len = seg_len;
                    start += span(seg_len, width1);
                    curr_len -= seg_len;
                    let starts = &self.seqs[seq1].starts;
                    if lo_start_i == start_i && lo_start_i != begin(starts) {
                        lo_start_i = prev(starts, lo_start_i);
                    }
                }
            }
        }
        Ok((lo_start_i, hi_start_i))
    }

    /// The rows of `prev_seg` cut after `len1` of its letters (its first `len1` stay in
    /// `prev_seg`, the `len2` after them go to `seg`): the `create rows info` loops of `place`. A
    /// row of `seq1`'s strand starts `seg` after its first `len1` letters; a row of the other
    /// strand, whose letters run the other way, starts `prev_seg` after its first `len2` and `seg`
    /// at the old start.
    ///
    /// Each write replaces the `CRef` that the row's map held at its position, and the first row
    /// write after which no map holds `prev_seg` (`Mix::held`; `seg` already holds the new
    /// segment, as NCBI's `seg = new` comes before the loop) frees it while `ITERATE` still walks
    /// its `m_StartIts`: `MixError::NcbiFreesSegment`. A row of the other strand keeps it (its
    /// first write puts it `len2` letters on, at least one). On a row of `seq1`'s strand a cut of
    /// 0 letters (`len1` 0: a match 1 or 2 positions into a segment of a row of the width 3 in the
    /// look back of `place`, or of length 0 at a segment's start) writes at `tmp_start` itself,
    /// which replaces `prev_seg` where `tmp_start` is its start. A start iterator can name another
    /// segment's start (a row of the width 3 with starts of two frames: the iterator steps of
    /// NCBI's cuts and walks, which this merge copies, leave it on the start after the one its
    /// segment had, `split_rows` and `merge_match`), so such a write can replace another segment
    /// and leave `prev_seg` held, and a write of a longer cut can replace it: NCBI's reference
    /// count decides, not the strands. A replaced segment other than `prev_seg` that nothing
    /// holds any more is freed without a later read (no list holds it; `x_Merge` reads segments
    /// through the rows' maps).
    ///
    /// The start after a row's `tmp_start` is the new one, except after a cut of 0 letters, where
    /// it is the start after `tmp_start`, and a row whose last start is `tmp_start` has none:
    /// NCBI's step of `tmp_start_i` past that start stores `end()` as the new segment's start on
    /// that row (alnmerger.cpp:544,608), as this merge does. Storing it is defined and the merge
    /// goes on; a later read or step of it is undefined behavior (`MixError::NcbiStepsOffStarts`,
    /// at that read: here, a later cut of the new segment reads each row's `tmp_start` first,
    /// alnmerger.cpp:541,552,604,615).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:533-563,592-628
    fn split_rows(
        &mut self,
        seq1: SeqIx,
        prev_seg: SegIx,
        seg: SegIx,
        len1: u32,
        len2: u32,
    ) -> Result<(), MixError> {
        let plus1 = self.seqs[seq1].positive_strand;
        let rows: Vec<(SeqIx, PackedIt)> =
            self.segs[prev_seg].start_its.values().copied().collect();
        for (seq, it) in rows {
            // `tmp_start_i->first`: a stored `end()` is read here (alnmerger.cpp:541,552,604,615).
            let tmp_start = it.start()?;
            let width = self.seqs[seq].width;
            if self.seqs[seq].positive_strand == plus1 {
                let at = tmp_start + span(len1, width);
                let replaced = self.seqs[seq].starts.insert(at, seg as u32);
                if replaced == Some(prev_seg as u32) && !self.held(prev_seg) {
                    return Err(MixError::NcbiFreesSegment);
                }
                // The step of `tmp_start_i` to the next start: `end()` past the row's last
                // start (alnmerger.cpp:544,608).
                let after = next(&self.seqs[seq].starts, Some(tmp_start));
                self.set_start_iterator(seg, seq, after);
            } else {
                let at = tmp_start + span(len2, width);
                self.seqs[seq].starts.insert(at, prev_seg as u32);
                self.seqs[seq].starts.insert(tmp_start, seg as u32);
                self.set_start_iterator(seg, seq, Some(tmp_start));
                // `at` lies after `tmp_start` (`len2` is at least 1).
                let after = next(&self.seqs[seq].starts, Some(tmp_start)).ok_or(
                    MixError::Internal("the start after a cut of the other strand"),
                )?;
                self.set_start_iterator(prev_seg, seq, Some(after));
            }
        }
        Ok(())
    }

    /// `x_Merge` for these flags, then `BuildRows`, `Build` with false, true and false,
    /// `FillUnalignedRegions` and `x_CreateDenseg` (alnmerger.cpp:822-830).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:101-133
    /// The refseq of the first pass is the first sequence in every Dense-seg (moved to the front
    /// of `m_Seqs`, the single refseq), else the first sequence of `m_Seqs`. The query is in every
    /// Dense-seg of the search programs' sections: it is the single refseq, unless a TBLASTX HSP of
    /// the query's own Bioseq counted it twice (`Mix::add`); then the query, first in `m_Seqs`,
    /// stays the refseq of the first pass. Row 0 of a Dense-seg may be another sequence than the
    /// section's query (`super::Hsp::query`: blast_formatter's Seq-aligns whose query ids find
    /// other sequences): then no sequence need be in every Dense-seg. The Dense-segs are
    /// independent (`m_IndependentDSs`) where the mix has more than one and no sequence is in two
    /// of them (the loop stops at the single refseq, so a sequence after it is not read).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:160-277
    /// The first pass takes every match in score order: a match of the refseq is merged
    /// (`Mix::merge_match`, after swapping its rows where the refseq is its second row), any other
    /// goes to the `m_MatchList` of its rows (a candidate of the next refseqs). A later pass walks
    /// its refseq's `m_MatchList`, the matches erased from it as they are used (`MixSeq::match_list`
    /// keeps each match's place, `MixMatch::slots`; a match of a sequence with itself is in the
    /// list twice, the second place erased with the first's use, which is NCBI's second increment
    /// of `match_list_i`). The next refseq is the first sequence of `m_Seqs` with candidates that
    /// the last refseq linked (`m_RefBy`), else the first with candidates; none ends the merge.
    /// NCBI's two throws for a refseq found again ("Infinitue loop detected") cannot happen: the
    /// refseq's `m_RefBy` is cleared just before the search, and its list is empty at the end of
    /// its pass (every match of it is erased as it is used).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:468-481
    /// A match of a later pass whose first row has no start yet, in a mix of Dense-segs that are
    /// not independent and without a single refseq, clears every `m_MatchList` and ends the merge
    /// (`Mix::merge_match` returns `ControlFlow::Break`): the rows of the first pass are the
    /// alignment.
    fn merge(&mut self) -> Result<(), MixError> {
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:279-286
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmatch.cpp:62-87
        // (A stable sort of indices: `sort_by_key` keeps equal scores in input order.)
        let mut order: Vec<usize> = (0..self.matches.len()).collect();
        order.sort_by_key(|&index| std::cmp::Reverse(self.matches[index].score));
        // `Find the refseq (if such exists)`, cited above.
        self.single_refseq = false;
        self.independent_dss = self.ds_cnt > 1;
        let mut first = true;
        for index in 0..self.order.len() {
            let ds_cnt = self.seqs[self.order[index]].ds_cnt;
            if ds_cnt > 1 {
                self.independent_dss = false;
            }
            if ds_cnt == self.ds_cnt {
                self.single_refseq = true;
                if !first {
                    let refseq = self.order.remove(index);
                    self.order.insert(0, refseq);
                }
                break;
            }
            first = false;
        }
        for (seq_idx, &seq) in self.order.iter().enumerate() {
            self.seqs[seq].seq_idx = seq_idx as i32;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:138-145
        // Where the mix holds proteins and other sequences (or the HSPs were added with
        // `fForceTranslation`) each sequence's rows take the width 1 of a protein or 3; else the
        // Dense-segs' widths stay.
        if self.sets_widths() {
            for &seq in &self.order {
                self.seqs[seq].width = if self.seqs[seq].is_aa { 1 } else { 3 };
            }
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:177-226
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:203-237
        let Some(&first_seq) = self.order.first().filter(|_| !order.is_empty()) else {
            // (A mix without matches, whose first pass NCBI's merge would start by taking a match
            // from its empty list. Not because every HSP has a segment: `add` makes no match of a
            // segment gapped on both rows, yet adds the HSP. A mix has a match once one of its
            // HSPs has a start in a row, as every HSP that reaches it has: a search's HSPs align
            // letters, and for these formats blast_formatter refuses first a Dense-seg without
            // segments (`report::serial::seqalign_read::check_counts`) and one with a row without
            // letters (`seqalign_read::check_pair`). NCBI BLAST+ does not merge either: its
            // `GetSeqStop` of their empty row throws before the query's description table.)
            return Err(MixError::Internal("a mix without matches"));
        };
        let mut refseq = first_seq;
        let mut first_refseq = true;
        let mut match_i = 0usize;
        // `match_list_i`: the place in the refseq's `match_list` of a later pass.
        let mut match_list_i = 0usize;
        loop {
            if !first_refseq {
                let list = &self.seqs[refseq].match_list;
                while list.get(match_list_i).is_some_and(Option::is_none) {
                    match_list_i += 1;
                }
            }
            let at_end = if first_refseq {
                match_i == order.len() && !order.is_empty()
            } else {
                self.seqs[refseq].live == 0 || match_list_i == self.seqs[refseq].match_list.len()
            };
            if at_end {
                self.seqs[refseq].ref_by = None;
                let connected = self.order.iter().copied().find(|&seq| {
                    self.seqs[seq].live > 0 && self.seqs[seq].ref_by.map(Ix::get) == Some(refseq)
                });
                if let Some(seq) = connected {
                    if seq == refseq {
                        return Err(MixError::Internal(
                            "a refseq linked to itself after its pass",
                        ));
                    }
                    refseq = seq;
                }
                if self.seqs[refseq].ref_by.is_none() {
                    if let Some(seq) = self
                        .order
                        .iter()
                        .copied()
                        .find(|&seq| self.seqs[seq].live > 0)
                    {
                        if seq == refseq {
                            return Err(MixError::Internal(
                                "a refseq with candidates after its pass",
                            ));
                        }
                        refseq = seq;
                    }
                }
                if self.seqs[refseq].live == 0 {
                    break;
                }
                first_refseq = false;
                match_list_i = 0;
                continue;
            }
            let index = if first_refseq {
                match_i += 1;
                order[match_i - 1]
            } else {
                match_list_i += 1;
                self.seqs[refseq].match_list[match_list_i - 1]
                    .ok_or(MixError::Internal("an erased place of a refseq's matches"))?
                    .get()
            };
            let mut matched = self.matches[index];
            let (seq1, seq2) = (matched.seq1.get(), matched.seq2.map(Ix::get));
            if seq1 != refseq && seq2 != Some(refseq) {
                // A candidate of its rows for their passes.
                let slot1 = self.push_match(seq1, index);
                let slot2 = seq2.map_or(0, |seq2| self.push_match(seq2, index));
                self.matches[index].slots = [slot1, slot2];
                continue;
            }
            let mut starts = self.match_starts(index, &matched);
            if seq1 != refseq {
                // `m_AlnSeq2` is the refseq: the match's rows swapped (and their places and starts).
                matched = MixMatch {
                    seq1: Ix::new(refseq),
                    start1: matched.start2,
                    seq2: Some(matched.seq1),
                    start2: matched.start1,
                    slots: [matched.slots[1], matched.slots[0]],
                    ..matched
                };
                starts.swap(0, 1);
            }
            if !first_refseq {
                // `this match is used, erase from seq1 list`.
                self.erase_match(matched.seq1.get(), matched.slots[0]);
            }
            if self
                .merge_match(matched, starts, refseq, first_refseq)?
                .is_break()
            {
                for seq in &mut self.seqs {
                    seq.match_list.clear();
                    seq.live = 0;
                }
                break;
            }
        }
        Ok(())
    }

    /// One match of the refseq (`seq1`), from `// save the match info into the segments map`.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:349-380
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:379-416
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:687-818
    /// A width-3 refseq (a TBLASTN subject's row in a later pass, its insertions) first goes to the
    /// row of its frame (alnmerger.cpp:335-349, `x_SetSeqFrame` of `match` and `match->m_AlnSeq1`), from
    /// which the proper row is looked for. Every row of a TBLASTN HSP has its frame (`start % 3`
    /// of each of its segments is the same), so that row is at or before the HSP's own.
    ///
    /// The row of an ordinary subject's HSP holds that HSP's aligned segments alone, which never
    /// share a subject position: there the walk never meets a position of the row.
    ///
    /// A query read at the width 3 whose letters are a protein's (module doc) has a row per frame,
    /// and the first match placed on each row of the query sets the `m_DsIdx` of its second row
    /// (`place`), which is the subject's first row whatever the match's Dense-seg (`x_SecondRowFits`
    /// has not moved it yet). So a later frame's first match gives the subject's first row to the
    /// HSP of that match: the HSPs of the subject after it can then fit that row too (their
    /// segments meet the earlier HSP's there, `X_MERGE_START_ITERATOR`, or join them), and a match
    /// of a later pass that looks for the row of the first HSP finds none
    /// (`X_MERGE_PROPER_ROW`, `MixError::NcbiThrows`).
    ///
    /// The query's own Bioseq added with `fForceTranslation` (TBLASTX, `Mix::add`): a match of
    /// such an HSP has the query's sequence on both sides. `x_SetSeqFrame` of the second row
    /// compares the row with the match's first row (whether `seq` is `match->m_AlnSeq1`, both the query's
    /// row of the group's frame) and takes the frame of the query's start, so the second row is
    /// the query's own row; `x_SecondRowFits` gives it the first such HSP (its `m_DsIdx`) and
    /// every later one a new extra row of the query. The first one's walk runs on the row of the
    /// query's starts: at a start that exists it joins the two segments (`this position already
    /// exists`, which is how the record's HSP with itself in the same frame folds into the query's
    /// row), and a start that does not exist throws, because the query's segment there already has
    /// the row's start iterator (`X_MERGE_START_ITERATOR`, `MixError::NcbiThrows`). A join of two
    /// segments of the query's row (a first such HSP whose subject positions are starts of the
    /// query's other matches, as in a tandem repeat) can leave the row's segments in a loop, which
    /// `build` then meets (`BUILD_INFINITE_LOOP`).
    fn merge_match(
        &mut self,
        matched: MixMatch,
        [abs1, abs2]: [u64; 2],
        refseq: SeqIx,
        first_refseq: bool,
    ) -> Result<ControlFlow<()>, MixError> {
        let mut seq1 = matched.seq1.get();
        if self.seqs[seq1].width == 3 {
            seq1 = self.set_seq_frame(seq1, abs1, matched.ds_idx);
        }
        if !first_refseq {
            loop {
                if self.seqs[seq1].ds_idx == matched.ds_idx {
                    break;
                }
                match self.seqs[seq1].extra_row.map(Ix::get) {
                    Some(row) => seq1 = row,
                    None => {
                        return Err(MixError::NcbiThrows(NcbiException::new(
                            X_MERGE_PROPER_ROW,
                            X_MERGE_PROPER_ROW_MESSAGE,
                        )))
                    }
                }
            }
        }
        let mut seq2 = matched.seq2.map(Ix::get);
        let mut fits = true;
        if let Some(mut row) = seq2 {
            self.seqs[row].ref_by = Some(Ix::new(refseq));
            if !first_refseq {
                // `this match is used erase from seq2 list`.
                self.erase_match(row, matched.slots[1]);
            }
            if self.seqs[row].width == 3 {
                // `frame` is `m_Start1` where `seq` is `match->m_AlnSeq1`, else `m_Start2`, modulo 3 (alnmerger.cpp:
                // 1272-1276, cited at `set_seq_frame`): the query's start where the second row
                // is the first row's sequence (its own Bioseq, `Mix::add`).
                let start = if row == seq1 { abs1 } else { abs2 };
                row = self.set_seq_frame(row, start, matched.ds_idx);
            }
            fits = self.second_row_fits(row, matched.ds_idx);
            seq2 = Some(row);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:468-481
        if self.seqs[seq1].starts.is_empty()
            && !self.independent_dss
            && !(self.single_refseq || first_refseq)
        {
            return Ok(ControlFlow::Break(()));
        }
        let (lo_start_i, hi_start_i) = self.place(seq1, seq2, abs1, &matched)?;
        let Some(mut row) = seq2 else {
            return Ok(ControlFlow::Continue(()));
        };
        while !fits {
            match self.seqs[row].extra_row.map(Ix::get) {
                None => {
                    let mut extra = MixSeq::new(self.seqs[row].key);
                    extra.width = self.seqs[row].width;
                    extra.frame = (abs2 % 3) as i32;
                    extra.seq_idx = self.seqs[row].seq_idx;
                    extra.child_idx = self.seqs[row].child_idx + 1;
                    extra.ds_idx = matched.ds_idx;
                    self.seqs.push(extra);
                    let extra = self.seqs.len() - 1;
                    self.extra_rows.push(extra);
                    self.seqs[row].extra_row = Some(Ix::new(extra));
                    row = extra;
                    break;
                }
                Some(extra) => {
                    row = extra;
                    fits = self.second_row_fits(row, matched.ds_idx);
                }
            }
        }
        if self.seqs[row].starts.is_empty() {
            self.seqs[row].positive_strand = if self.seqs[seq1].positive_strand {
                !matched.strands_differ
            } else {
                matched.strands_differ
            };
        }
        let width2 = self.seqs[row].width;
        let mut start = abs2;
        let mut start2_i = lower_bound(&self.seqs[row].starts, abs2);
        let mut start_i = if matched.strands_differ {
            hi_start_i
        } else {
            lo_start_i
        };
        let end2 = abs2 + span(matched.len, width2);
        while start < end2 {
            // `start_i` walks the first row's segments of the match. Where an earlier join of a
            // second row's walk (alnmerger.cpp:769) left one segment at two starts of the first
            // row, a cut of that segment is written through its start iterator at the other start,
            // so the segments from the match's start to the row's last start hold fewer letters
            // than the match and `start_i` passes the row's last start before the walk ends; NCBI
            // then reads the segment of the row's `end()` (`start_i->second`, alnmerger.cpp:757 or
            // 780), undefined behavior (`MixError::NcbiStepsOffStarts`).
            let seg =
                self.seqs[seq1].starts[&start_i.ok_or(MixError::NcbiStepsOffStarts)?] as usize;
            if start2_i == Some(start) {
                // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:753-771
                // (Only a row of the query's own Bioseq has the start: the query's row, whose
                // walk meets the starts of the query's matches. The segment left without rows
                // is in no list.)
                let existing = self.seqs[row].starts[&start] as usize;
                if existing != seg {
                    let rows: Vec<(SeqIx, PackedIt)> =
                        self.segs[existing].start_its.values().copied().collect();
                    for (tmp_seq, it) in rows {
                        // The join writes the segment through each row's start iterator, a
                        // stored `end()` too (alnmerger.cpp:769).
                        let at = it.start()?;
                        self.seqs[tmp_seq].starts.insert(at, seg as u32);
                        self.set_start_iterator(seg, tmp_seq, Some(at));
                    }
                }
            } else {
                // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:779-795
                // The step back of `start2_i` starts from the iterator that the last turn's step
                // forward of it left, which names the new start only where that was the first start
                // after `start`. A segment whose letters on the row span a start of another frame
                // (a row of the width 3 with starts of two frames) leaves it behind `start`, and
                // the step back names the start before it, which becomes the segment's start
                // iterator here and the walk's `start2_i`; at the row's first start it is NCBI's
                // decrement of `begin()`, undefined behavior (`MixError::NcbiStepsOffStarts`).
                // Without that lag `start2_i` is the first start after `start` or `end()` (the
                // step forward of the last turn left it after the last turn's start, and no start
                // lies between that and this one but `start` itself), so the step back names
                // `start`, the new start, without a search of the row's starts.
                self.seqs[row].starts.insert(start, seg as u32);
                let at = match start2_i {
                    Some(lag) if lag < start => {
                        let starts2 = &self.seqs[row].starts;
                        if start2_i == begin(starts2) {
                            return Err(MixError::NcbiStepsOffStarts);
                        }
                        prev(starts2, start2_i).expect("a start before `start2_i`")
                    }
                    _ => start,
                };
                start2_i = Some(at);
                let key = (self.seqs[row].seq_idx, self.seqs[row].child_idx);
                if self.segs[seg].start_its.contains_key(&key) {
                    return Err(MixError::NcbiThrows(NcbiException::new(
                        X_MERGE_START_ITERATOR,
                        X_MERGE_START_ITERATOR_MESSAGE,
                    )));
                }
                self.set_start_iterator(seg, row, Some(at));
            }
            start += span(self.segs[seg].len, width2);
            start2_i = next(&self.seqs[row].starts, start2_i);
            let starts = &self.seqs[seq1].starts;
            if matched.strands_differ {
                if start_i != begin(starts) {
                    start_i = prev(starts, start_i);
                }
            } else {
                start_i = next(starts, start_i);
            }
        }
        Ok(ControlFlow::Continue(()))
    }

    /// `x_SetSeqFrame`: the row of `seq`'s chain (`m_ExtraRow`) in the frame `start % 3` of a
    /// match at `start` of Dense-seg `ds_idx`: `seq` itself while it has no start (it takes that
    /// frame), else the first row of the chain in that frame, else a new row at the chain's end.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1268-1302
    /// (`match` is the merge's copy of the match, alnmerger.cpp:417-422: the row it moves to is
    /// that copy's `m_AlnSeq2`.)
    fn set_seq_frame(&mut self, mut seq: SeqIx, start: u64, ds_idx: u32) -> SeqIx {
        let frame = (start % 3) as i32;
        if self.seqs[seq].starts.is_empty() {
            self.seqs[seq].frame = frame;
            return seq;
        }
        while self.seqs[seq].frame != frame {
            match self.seqs[seq].extra_row.map(Ix::get) {
                None => {
                    let mut new_seq = MixSeq::new(self.seqs[seq].key);
                    new_seq.positive_strand = self.seqs[seq].positive_strand;
                    new_seq.width = self.seqs[seq].width;
                    new_seq.frame = frame;
                    new_seq.seq_idx = self.seqs[seq].seq_idx;
                    new_seq.child_idx = self.seqs[seq].child_idx + 1;
                    new_seq.ds_idx = ds_idx;
                    self.seqs.push(new_seq);
                    let new_seq = self.seqs.len() - 1;
                    self.extra_rows.push(new_seq);
                    self.seqs[seq].extra_row = Some(Ix::new(new_seq));
                    return new_seq;
                }
                Some(extra) => seq = extra,
            }
        }
        seq
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:265-283
    fn build_rows(&mut self) {
        self.rows.clear();
        let mut count = 0;
        for index in 0..self.order.len() {
            let mut seq = self.order[index];
            if !self.seqs[seq].starts.is_empty() {
                self.rows.push(seq);
                self.seqs[seq].row_idx = count;
                count += 1;
                while let Some(extra) = self.seqs[seq].extra_row.map(Ix::get) {
                    seq = extra;
                    self.seqs[seq].row_idx = count;
                    count += 1;
                    self.rows.push(seq);
                }
            }
        }
    }

    /// `Build` with `gap_join` false, `min_gap` true and `remove_leading_and_trailing_gaps` false.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:58-271
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:286-294
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:286-296
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:216-224
    /// A minus-strand row is read from its last start down. `InitExtraRowsStartIts` sets the same
    /// of every extra row (`m_ExtraRows`), also of one that `BuildRows` left out with the sequence
    /// of its first row (`MixError::NcbiAborts`).
    fn build(&mut self) -> Result<(), MixError> {
        for index in 0..self.rows.len() {
            let row = self.rows[index];
            self.seqs[row].current = PackedIt::of(self.first_current(row));
        }
        for index in 0..self.extra_rows.len() {
            let row = self.extra_rows[index];
            self.seqs[row].current = PackedIt::of(self.first_current(row));
        }
        let mut gapped: Vec<SegIx> = Vec::new();
        let mut refseq_it = 0;
        let mut orig_refseq = true;
        loop {
            let mut refseq = None;
            while refseq_it < self.rows.len() {
                let row = self.rows[refseq_it];
                refseq_it += 1;
                if self.seqs[row].current.get().is_some() {
                    refseq = Some(row);
                    break;
                }
            }
            let Some(refseq) = refseq else {
                if !gapped.is_empty() {
                    self.minimize_gaps(&mut gapped)?;
                    self.segments.append(&mut gapped);
                }
                break;
            };
            while let Some(current) = self.seqs[refseq].current.get() {
                let first = self.seqs[refseq].starts[&current] as usize;
                let mut stack = vec![first];
                let mut on_stack = BTreeSet::from([first]);
                while let Some(&top) = stack.last() {
                    let mut pop_seg = true;
                    for &(row, at) in self.segs[top].start_its.values() {
                        // The release build compares the two iterators only (the reads at
                        // alnsegments.cpp:137-138 are under `#if _DEBUG`): a start iterator that
                        // is the row's `end()` equals a `current` past the row's last start.
                        let current = self.seqs[row].current.get();
                        if self.seqs[row].current != at {
                            // NCBI reference (598d8ae6): c++/include/corelib/ncbiobj.hpp:489-496
                            // NCBI reference (598d8ae6): c++/src/corelib/ncbiobj.cpp:785-805
                            // (The push of `current`'s segment, alnsegments.cpp:161, cited above,
                            // takes a reference to it: past the row's end, `NcbiReadsPastEnd`.)
                            let left = self.seqs[row].starts
                                [&current.ok_or(MixError::NcbiReadsPastEnd)?]
                                as usize;
                            stack.push(left);
                            if !on_stack.insert(left) {
                                // NCBI's throw (cited above), which the query's own Bioseq with
                                // `fForceTranslation` (`merge_match`), a query read at the width
                                // 3 whose letters are a protein's (module doc), and a translated
                                // row that runs from its high end with the plus strand reach
                                // (`serial::seqalign::high_end_row_segments`: blast_formatter's
                                // BLASTX query and TBLASTN subject rows of a strand other than
                                // minus, whose starts fall where the other row's rise).
                                return Err(MixError::NcbiThrows(NcbiException::new(
                                    BUILD_INFINITE_LOOP,
                                    BUILD_INFINITE_LOOP_MESSAGE,
                                )));
                            }
                            pop_seg = false;
                            break;
                        }
                    }
                    if !pop_seg {
                        continue;
                    }
                    let rows: Vec<SeqIx> = self.segs[top]
                        .start_its
                        .values()
                        .map(|&(row, _)| row)
                        .collect();
                    for row in rows {
                        let (current, starts) =
                            (self.seqs[row].current.get(), &self.seqs[row].starts);
                        self.seqs[row].current = PackedIt::of(if self.seqs[row].positive_strand {
                            // The step forward of `current` (alnsegments.cpp:217) that a start
                            // iterator at the row's `end()` let pass: undefined behavior.
                            next(starts, Some(current.ok_or(MixError::NcbiStepsOffStarts)?))
                        } else if current == begin(starts) {
                            None
                        } else {
                            prev(starts, current)
                        });
                    }
                    stack.pop();
                    if !stack.is_empty() {
                        gapped.push(top);
                    } else {
                        if !gapped.is_empty() {
                            self.minimize_gaps(&mut gapped)?;
                            if orig_refseq {
                                self.segments.append(&mut gapped);
                            }
                        }
                        if orig_refseq {
                            self.segments.push(top);
                        } else {
                            gapped.push(top);
                        }
                    }
                }
            }
            orig_refseq = false;
        }
        Ok(())
    }

    /// The first start of `row` that `Build` reads (`InitRowsStartIts`): its first, or the last
    /// of a minus-strand row; `None` (`end()`) for a row without starts.
    fn first_current(&self, row: SeqIx) -> It {
        let starts = &self.seqs[row].starts;
        if self.seqs[row].positive_strand {
            begin(starts)
        } else {
            last(starts)
        }
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:438-543
    /// The run of segments that ends at a segment sharing a row with an earlier one includes that
    /// segment (`seg_i_end` is advanced before the run is cut), as NCBI's does.
    fn minimize_gaps(&mut self, gapped: &mut Vec<SegIx>) -> Result<(), MixError> {
        let mut new_segs = Vec::new();
        let mut seg_i_begin = 0;
        let mut seg_i_end = 0;
        let mut len_map: BTreeMap<u32, SegIx> = BTreeMap::new();
        let mut lens: BTreeSet<u32> = BTreeSet::new();
        while seg_i_end < gapped.len() {
            lens.insert(self.segs[gapped[seg_i_end]].len);
            let possible = gapped[seg_i_begin..seg_i_end].iter().all(|&seg1| {
                self.segs[gapped[seg_i_end]]
                    .start_its
                    .keys()
                    .all(|key| !self.segs[seg1].start_its.contains_key(key))
            });
            seg_i_end += 1;
            if !possible || seg_i_end == gapped.len() {
                let mut len_so_far = 0;
                for &len in &lens {
                    let seg = self.new_segment(len - len_so_far);
                    len_so_far += self.segs[seg].len;
                    len_map.insert(len, seg);
                }
                for &orig in &gapped[seg_i_begin..seg_i_end] {
                    let orig_len = self.segs[orig].len;
                    let rows: Vec<(SeqIx, PackedIt)> =
                        self.segs[orig].start_its.values().copied().collect();
                    for (seq, it) in rows {
                        // `st_it->second->first` (alnsegments.cpp:510).
                        let orig_start = it.start()?;
                        let (plus, width) = (self.seqs[seq].positive_strand, self.seqs[seq].width);
                        let mut len_so_far = 0;
                        for (_, &seg) in len_map.range(..=orig_len) {
                            let offset = if plus {
                                len_so_far
                            } else {
                                orig_len - len_so_far - self.segs[seg].len
                            };
                            let this_start = orig_start + span(offset, width);
                            self.seqs[seq].starts.insert(this_start, seg as u32);
                            self.set_start_iterator(seg, seq, Some(this_start));
                            len_so_far += self.segs[seg].len;
                        }
                    }
                }
                new_segs.extend(len_map.values().copied());
                len_map.clear();
                lens.clear();
                seg_i_begin = seg_i_end;
            }
        }
        *gapped = new_segs;
        Ok(())
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:286-338
    /// The new segment's start iterator is the row's start next to that of the segment being read
    /// (`start_i` moved back by one, or on by one on the minus strand). That is the fill's own
    /// start where no start of the row lies between the two, as in every section of one width; a
    /// section that mixes the widths can put a start of another frame there (module doc), which
    /// the iterator then names, as NCBI's does (line RG-KB item aln-mix). The fill of a row's
    /// stretch goes before the segment being read, whose own rows are then still read from it
    /// (`seg_i` points to it again after the insertion).
    ///
    /// After a segment of length 0 of a plus-strand row the fill starts at that segment's own
    /// start (`prev_start + prev_len * width`), so the write into the row's map replaces the row's
    /// `CRef` of it. Where that was its last (`Mix::held`: it is not `x_Merge`'s `seg`, the only
    /// other `CRef` that a segment of length 0 has there), NCBI frees it there, and
    /// `x_CreateDenseg` reads it through `m_Segments` (alnmerger.cpp:1196-1210, cited at
    /// `create_denseg`): a read of freed memory, `MixError::NcbiFreesSegment`, at the first such
    /// replacement (official NCBI BLAST+ 2.17.0 crashed with SIGSEGV in our runs; valgrind names
    /// the block "free'd by `FillUnalignedRegions`", the review 3 of line RG T3c, case r11_001). A
    /// fill that writes at a start where the row's map still holds the replaced segment at another
    /// one frees nothing (`Mix::held`). A segment that
    /// `m_Segments` does not list is read by nothing after its free. Only BLASTX's HSPs of length
    /// 0 make segments of length 0, on the query's rows of the first frame group, which are plus
    /// (`fPreserveRows`, `place`): no minus-strand row holds one (there the fill starts at the end
    /// of the segment being read, that segment's own start only for a length of 0). The only
    /// other stop of this function, `MixError::NcbiAborts`, needs the query's own Bioseq, which a
    /// BLASTX subject is only as a database sequence whose Seq-id names the query's record
    /// (`pairwise::blastx_section_hsps`, line RG-KB item 12g).
    ///
    /// A row that `BuildRows` left out keeps the `m_RowIdx` of -1 of `CAlnMixSeq()`: the extra
    /// rows of a sequence without starts, the query's own Bioseq whose `m_AnotherRow` kept none
    /// (`place`). NCBI's `starts[rowidx]` and `lens[rowidx]` then write before their vectors'
    /// buffers (the stores of the previous start and the previous length, a length of at least
    /// 1), and glibc stops NCBI when it frees them (`double free or corruption (out)`, exit
    /// 134): no section to write, `MixError::NcbiAborts` (line RG T3a, PD-LOSAT-NCBI-DEFECTS
    /// rule 3).
    fn fill_unaligned_regions(&mut self) -> Result<(), MixError> {
        // Each row's previous start, `u64::MAX` before its first (NCBI's -1).
        let mut starts = vec![u64::MAX; self.rows.len()];
        let mut lens = vec![0u32; self.rows.len()];
        let mut seg_i = 0;
        while seg_i < self.segments.len() {
            let current = self.segments[seg_i];
            let len = self.segs[current].len;
            let rows: Vec<(SeqIx, PackedIt)> =
                self.segs[current].start_its.values().copied().collect();
            for (row, it) in rows {
                let Ok(rowidx) = usize::try_from(self.seqs[row].row_idx) else {
                    return Err(MixError::NcbiAborts);
                };
                // `start_its_i->second->first` (alnsegments.cpp:305), after the row's index.
                let start = it.start()?;
                let (prev_start, prev_len) = (starts[rowidx], lens[rowidx]);
                let (plus, width) = (self.seqs[row].positive_strand, self.seqs[row].width);
                let start_plus_len = start + span(len, width);
                if prev_start != u64::MAX {
                    let prev_start_plus_len = prev_start.wrapping_add(span(prev_len, width));
                    if plus && prev_start_plus_len < start || !plus && start_plus_len < prev_start {
                        let (new_start, gap) = if plus {
                            (prev_start_plus_len, start - prev_start_plus_len)
                        } else {
                            (start_plus_len, prev_start - start_plus_len)
                        };
                        // NCBI's `TSeqLen` of the unaligned letters between two segments of a row.
                        let seg_len = u32::try_from(gap / u64::from(width)).map_err(|_| {
                            MixError::Internal("an unaligned region of 2^32 letters or more")
                        })?;
                        let seg = self.new_segment(seg_len);
                        if let Some(old) = self.seqs[row].starts.insert(new_start, seg as u32) {
                            // The map's `CRef` of `old` goes (`MixError::NcbiFreesSegment`): its
                            // last one frees it, which `x_CreateDenseg` reads where `m_Segments`
                            // lists it.
                            let old = old as usize;
                            if !self.held(old) && self.segments.contains(&old) {
                                return Err(MixError::NcbiFreesSegment);
                            }
                        }
                        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnsegments.cpp:323-329
                        // The row's start next to the segment being read: `new_start` was just
                        // inserted on that side of `start`, so there is one.
                        let starts_of_row = &self.seqs[row].starts;
                        let at = if plus {
                            prev(starts_of_row, Some(start))
                        } else {
                            next(starts_of_row, Some(start))
                        }
                        .ok_or(MixError::Internal("the fill's start"))?;
                        self.set_start_iterator(seg, row, Some(at));
                        self.segments.insert(seg_i, seg);
                        seg_i += 1;
                    }
                }
                starts[rowidx] = start;
                lens[rowidx] = len;
            }
            seg_i += 1;
        }
        Ok(())
    }

    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1156-1252
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1215-1240
    /// A row's strand is the same in every segment (kept once per row). Every row of a segment
    /// has a row index here (`fill_unaligned_regions` stops at one without).
    fn create_denseg(&self) -> Result<Denseg, MixError> {
        let numrows = self.rows.len();
        // One walk over each segment's rows, as `x_CreateDenseg`: each start as
        // `subject_pos::narrow` stores it (one that 32 bits do not hold in `wide`).
        let mut starts = vec![DENSEG_GAP; numrows * self.segments.len()];
        let mut wide = WidePositions::default();
        let mut lens = Vec::with_capacity(self.segments.len());
        let mut row_empty = vec![true; numrows];
        for (numseg, &seg) in self.segments.iter().enumerate() {
            lens.push(self.segs[seg].len);
            for &(row, it) in self.segs[seg].start_its.values() {
                let row_idx = usize::try_from(self.seqs[row].row_idx)
                    .map_err(|_| MixError::Internal("a segment's row has no row index"))?;
                // `st_it->second->first` (alnmerger.cpp:1208); `fill_unaligned_regions` read
                // every start iterator first.
                let start = it.start()?;
                let cell = numseg * numrows + row_idx;
                starts[cell] = wide.encode(cell, start);
                row_empty[row_idx] = false;
            }
        }
        let keep: Vec<usize> = (0..numrows).filter(|&row| !row_empty[row]).collect();
        // A row of a subject holds one Dense-seg (`second_row_fits`): of the copies of one record,
        // which are one Bioseq, it is the one that the Dense-seg aligns.
        // The rows of the query's own Bioseq after the first (`fForceTranslation`, `Mix::add`)
        // hold the record's subject positions: shown as that subject (its letters, label and
        // genetic code: `CAlnVec::SetGenCode` gives `m_SlaveGeneticCode` to every row but row 0,
        // showalign.cpp:2100-2101, cited at `super::write_section`). The query's first row is
        // row 0: it is the first sequence and has starts.
        let ids: Vec<SeqKey> = keep
            .iter()
            .enumerate()
            .map(
                |(index, &row)| match (self.seqs[self.rows[row]].key, self.query_bioseq) {
                    (SeqKey::Query, Some(subject)) if index > 0 => SeqKey::Subject(subject),
                    (SeqKey::Subject(subject), _) => {
                        let dense = self.seqs[self.rows[row]].ds_idx.checked_sub(1);
                        let copy = dense.and_then(|dense| self.copies.get(dense as usize));
                        SeqKey::Subject(copy.copied().unwrap_or(subject))
                    }
                    (key, _) => key,
                },
            )
            .collect();
        let plus: Vec<bool> = keep
            .iter()
            .map(|&row| self.seqs[self.rows[row]].positive_strand)
            .collect();
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:1230-1238
        // (A TBLASTN query whose Bioseq is not a protein, with nucleotide subjects, has no widths
        // in NCBI's Dense-seg, which holds nucleotides only: every row is shown at width 1, its
        // letters untranslated. The section of a PSSM query that the display cannot read reads
        // nothing of the merged Dense-seg, `super::write_unreadable_section`.)
        let widths: Vec<u32> = if self.sets_widths() {
            keep.iter()
                .map(|&row| self.seqs[self.rows[row]].width)
                .collect()
        } else {
            Vec::new()
        };
        let starts = if keep.len() == numrows {
            starts
        } else {
            if !wide.is_empty() {
                let mut kept_index = vec![0; numrows];
                for (index, &row) in keep.iter().enumerate() {
                    kept_index[row] = index;
                }
                wide.move_cells(|cell| cell / numrows * keep.len() + kept_index[cell % numrows]);
            }
            (0..lens.len())
                .flat_map(|seg| keep.iter().map(move |&row| (seg, row)))
                .map(|(seg, row)| starts[seg * numrows + row])
                .collect()
        };
        Ok(Denseg {
            ids,
            lens,
            starts,
            wide,
            plus,
            widths,
        })
    }
}

/// The merged Dense-seg of the HSPs `group` of a query's section (one frame group, in order):
/// `CAlnMix::Add` of each with the group's flag (`Hsps::add_flags`), then `Merge` with `fMinGap`,
/// `fQuerySeqMergeOnly` and `fFillUnalignedRegions`, and `GetDenseg`; `None` when every `Add` threw
/// (`hasAln` is false: no merge, and `GetDenseg` throws for the group).
pub(crate) fn merge(hsps: &Hsps, group: &[usize]) -> Result<Option<Denseg>, MixError> {
    let mut mix = Mix {
        seqs: Vec::new(),
        order: Vec::new(),
        by_key: BTreeMap::new(),
        matches: Vec::new(),
        wide_match_starts: WidePositions::default(),
        segs: Vec::new(),
        ds_cnt: 0,
        extra_rows: Vec::new(),
        rows: Vec::new(),
        segments: Vec::new(),
        query_width: hsps.query_width,
        subject_width: hsps.subject_width,
        translate_nuc_to_nuc: hsps.translate_nuc_to_nuc,
        contains_aa: false,
        contains_na: false,
        add_flags: AddFlags::PreserveRows,
        query_bioseq: hsps.query_bioseq,
        copies: Vec::new(),
        single_refseq: true,
        independent_dss: false,
        merge_seg: None,
    };
    let mut has_aln = false;
    for &index in group {
        let hsp = hsps.hsp(index);
        let counted = mix.ds_cnt;
        has_aln |= mix.add(hsp, hsps.add_flags(hsp.strands))?;
        if mix.ds_cnt > counted {
            mix.copies.extend(hsps.copy(index));
        }
    }
    if !has_aln {
        return Ok(None);
    }
    mix.merge()?;
    mix.build_rows();
    mix.build()?;
    mix.fill_unaligned_regions()?;
    mix.create_denseg().map(Some)
}

#[cfg(test)]
#[path = "aln_mix_tests.rs"]
mod tests;
