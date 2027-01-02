//! The query-anchored alignment section of `-outfmt 1` to `4` (NCBI's `CDisplaySeqalign` with
//! `eMergeAlign`): one query's HSPs merged into one multiple alignment anchored on the query
//! (`aln_mix`, NCBI's `CAlnMix`), read as NCBI's `CAlnVec` reads it (`aln_vec`), and written in
//! lines of `-line_length` columns, each row with its label, its first and last position, and in
//! formats 1 and 2 (`eMasterAnchored`) the letters that it inserts between the query's columns.
//! Formats 1 and 3 (`eShowIdentity`) print `.` for a letter equal to the query's.
//!
//! The rest of a report of these formats is outfmt 0's (`report::pairwise::PairwiseView`): this
//! module writes only what `DisplaySeqalign` writes in place of outfmt 0's alignments.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:633-649 (`s_SetFlags`)
//!
//! What the programs' Seq-aligns reach (lines RG T3a, T3b and T3c): Dense-segs of two rows
//! (BLASTN's minus-strand HSPs with the query on the minus strand; the Dense-diag of an ungapped
//! BLASTN HSP, `CreateDensegFromDendiag`, is the Dense-seg of its one segment), and the Std-segs
//! of the translated programs as `CreateDensegFromStdseg` makes them: TBLASTN's (a protein query
//! row of width 1, a nucleotide subject row of width 3 in its frame), BLASTX's (a nucleotide query
//! row of width 3, a protein subject row) and TBLASTX's (no widths: two nucleotide rows of the same
//! length, which `CAlnMix::Add` with `fForceTranslation` gives widths of 3, `x_ExtendDSWithWidths`).
//! A translated query's HSPs go into six groups by the query's frame (`s_GetStdsegMasterFrame`),
//! each merged and written on its own, under `For reading frame <f> of query sequence:` when more
//! than one group has HSPs (`write_section`). BLASTN's, BLASTP's and TBLASTN's are all in the
//! first group, added with `fPreserveRows`; TBLASTX's with `fForceTranslation`, and BLASTX's of a
//! minus frame with `fNegativeStrand`, which `Add` reads as `fForceTranslation` (`AddFlags`), but
//! for an HSP of length 0, which has no widths (`HspStrands::no_widths`: the first group, with
//! `fPreserveRows`), and for one whose query row has neither strand in its archive's Seq-align
//! (`blast_formatter`'s input, `HspStrands::strandless_query`): grouped under a minus frame, but
//! added with `fPreserveRows`, as its first strand is not minus.

mod aln_mix;
pub(crate) mod aln_vec;

use std::io::{self, Write};

use aln_vec::AlnMap;
use rustc_hash::FxHashMap;

use crate::core::subject_pos::{AlignRow, StoredStarts, SubjectPos, WidePositions, NARROW_NONE};

/// A sequence of a query's section, as NCBI's `CAlnMix` tells sequences apart (by their Bioseq
/// handle, `x_IdentifyAlnMixSeq`): the query, or a subject by the caller's key. The caller gives
/// one key per Bioseq: HSPs whose subjects NCBI's scope resolves to one Bioseq share a key.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) enum SeqKey {
    Query,
    Subject(u32),
    /// The query row of an HSP whose Bioseq is neither the section's query nor a subject's, by
    /// the caller's key (`Hsp::query`: blast_formatter's Seq-aligns whose query ids find other
    /// sequences than their query block's); the search programs have none.
    Row(u32),
}

/// One segment of an HSP's Dense-seg (two rows: the query, then the subject): the query's first
/// position (0-based, in the record, NCBI's `TSeqPos`), the subject's first position as
/// `subject_pos::narrow` stores it (escaped ones in `Hsps::wide_subjects`; `None` for a gap), and
/// its length.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Segment {
    pub(crate) query: Option<u32>,
    pub(crate) subject: Option<u32>,
    pub(crate) len: u32,
}

/// The strands of an HSP's Dense-seg rows and the query's frame (`Hsps::push_dense_seg`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct HspStrands {
    /// The query's row is on the minus strand: a minus-strand BLASTN HSP (`s_CollectSeqAlignData`
    /// puts the query on the minus strand), a BLASTX or TBLASTX HSP in a minus query frame.
    pub(crate) query_minus: bool,
    /// The subject's row is on the minus strand: a TBLASTN or TBLASTX HSP in a minus subject frame.
    pub(crate) subject_minus: bool,
    /// The query's frame in its record (`s_GetStdsegMasterFrame`: 1 to 3, -1 to -3) when the query
    /// is translated (BLASTX, TBLASTX); 0 otherwise.
    pub(crate) query_frame: i8,
    /// The Dense-seg has no widths: `CreateDensegFromStdseg` of the empty rows of a BLASTX HSP of
    /// length 0 (`serial::seqalign::empty_row_segments`) determines none and resets them
    /// (Seq_align.cpp:906-935). `DisplaySeqalign` puts such a Dense-seg in the first group, the
    /// query's frame +1, whatever its frame, and adds it with `fPreserveRows` (`Hsps::groups`,
    /// `Hsps::add_flags`).
    pub(crate) no_widths: bool,
}

impl HspStrands {
    /// `m_StrandsDiffer` of the HSP's matches (alnmatch.cpp:241-251, cited at `aln_mix::Mix::add`):
    /// one row on the minus strand and the other not (a protein row has no strand, read as plus).
    pub(crate) fn differ(self) -> bool {
        self.query_minus != self.subject_minus
    }

    /// The frame that `s_GetStdsegMasterFrame` reads of a translated query's first Std-seg
    /// (`query_frame`): the HSP's frame in the query's record (`frame`), or, where the query's row
    /// starts with a gap (`leading_gap`: the first segment's query interval is empty, so neither
    /// plus nor a stop), the minus frame that the record's length in nucleotides (`length`) alone
    /// gives, -(length % 3 + 1): NCBI BLAST+ 2.17.0 shows queries of 570, 571 and 572
    /// nucleotides under -1, -2 and -3.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-438
    pub(crate) fn master_frame(frame: i8, leading_gap: bool, length: usize) -> i8 {
        if leading_gap {
            -((length % 3) as i8 + 1)
        } else {
            frame
        }
    }

    /// The strands of an HSP whose translated query row has a strand other than plus and minus in
    /// its archive's Seq-align (`PairwiseConfig::strandless_query_rows`), made in the plus frame
    /// of the row's low end (as its rows show, `blast_formatter::pairwise::hsp_core`):
    /// `s_GetStdsegMasterFrame` reads every strand but plus as minus, of the stop of the first
    /// Std-seg's query interval (`GetStop`), so the HSP's group is the minus frame of the stop
    /// `stop` (1-based) of the row's first segment (`seqalign::first_segment_stop`) in the query's
    /// Bioseq of `length` nucleotides (`seqalign::minus_frame_of_high_end`, the one formula of
    /// `shown_frame` too): -1, -2 or -3 inside the Bioseq; -1, 0 or +1 past its end
    /// (blast_formatter's: a database record now shorter than the one searched, a protein Bioseq
    /// that NCBI's scope finds for the nucleotide row), where frame 0 is in no group
    /// (`Hsps::groups`). That stop is the row's high end where the row has one segment or runs
    /// from its high end (`high_end_row`), and lies codons below it in a row of more segments that
    /// runs up: the same frame inside the Bioseq, but past its end (the `int` remainder of a
    /// negative distance) the frame of that stop, as NCBI BLAST+ 2.17.0 groups a row whose first
    /// segment ends inside the Bioseq of 60 or 61 residues and its high end past it under -2 or
    /// -3. A row that starts with a gap keeps the minus frame of the record's length
    /// (`master_frame`; its first interval reads no strand): the frame that the plus frame of the
    /// row gave is negative only there. NCBI BLAST+ 2.17.0 groups such BLASTX and TBLASTX HSPs so.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-438
    pub(crate) fn strandless_query(self, stop: usize, length: usize) -> Self {
        if self.query_frame <= 0 {
            return self;
        }
        Self {
            query_frame: crate::report::serial::seqalign::minus_frame_of_high_end(
                stop,
                length,
                crate::core::subject_pos::AlignRow::Query,
            ),
            ..self
        }
    }
}

/// One HSP of a section (`Hsps::iter`): the key of its query row's sequence (`Query` but for
/// `Hsps::push_dense_seg`), its subject's key, its Dense-seg's segments (the first at `seg_base`
/// in the section's) and its rows' strands.
#[derive(Clone, Copy)]
pub(crate) struct Hsp<'a> {
    pub(crate) query: SeqKey,
    pub(crate) subject: u32,
    pub(crate) seg_base: usize,
    pub(crate) segments: &'a [Segment],
    pub(crate) wide_subjects: &'a WidePositions,
    pub(crate) strands: HspStrands,
    /// Whether the Bioseq of the query row (`query`) is a protein: its own where it is of the
    /// other molecule (`Hsps::set_query_unreadable`, `Hsps::set_other_query_row`), else the
    /// program's query's (another query's, `SeqKey::Row`, is of that molecule too) or the subject's
    /// whose Bioseq it is (`Hsps::set_subject_proteins`).
    pub(crate) query_protein: bool,
    /// Whether the subject's Bioseq is a protein (`Hsps::set_subject_proteins`).
    pub(crate) subject_protein: bool,
}

impl Hsp<'_> {
    /// The subject start of segment `seg_offset` (in `self.segments`) stored as `stored`.
    #[inline(always)]
    pub(super) fn subject_abs(&self, seg_offset: usize, stored: u32) -> u64 {
        self.wide_subjects
            .decode(self.seg_base + seg_offset, stored)
    }
}

/// Per-HSP header stored in [`Hsps::hsps`]: its subject key, end index in `segments` and its
/// strands (16 bytes; a subject's molecule is the section's, `Hsps::subject_proteins`).
#[derive(Clone, Copy)]
struct HspMeta {
    subject: u32,
    end: usize,
    strands: HspStrands,
}

/// The HSPs of one query's section in the order of its Seq-align set after the sort and the
/// prune of the report (`PruneSeqalign`): each with its subject's key and its segments.
#[derive(Clone)]
pub(crate) struct Hsps {
    segments: Vec<Segment>,
    /// The subject starts of `segments` that 32 bits do not hold, by segment index (empty for
    /// every ordinary input).
    wide_subjects: WidePositions,
    /// Each HSP's subject, the end of its segments in `segments` and `Hsp::strands`.
    hsps: Vec<HspMeta>,
    /// Each HSP's `Hsp::query` once one is not `SeqKey::Query` (`push_dense_seg`); empty while
    /// every HSP's query row is the section's query (the search programs').
    query_rows: Vec<SeqKey>,
    /// Each HSP's own subject once one is another copy of its Bioseq's record than the subject
    /// that names the Bioseq (`set_copy`); empty while every HSP's subject is that one.
    copies: Vec<u32>,
    /// The subject that is the query's own Bioseq (one record read as the query and as a subject
    /// with `-parse_deflines`), which `CAlnMix::Add` keeps on its own row (`fPreserveRows`).
    query_bioseq: Option<u32>,
    /// The aligned subjects that are that Bioseq, where the caller gives them (`add_query_subject`).
    query_subjects: Vec<u32>,
    /// The width of the query's row and of the subjects' rows in the HSPs' Dense-segs: 3 for a
    /// nucleotide sequence translated against proteins (BLASTX's query, TBLASTN's subjects,
    /// TBLASTX's both), whose starts are nucleotides and whose segments' lengths are residues;
    /// else 1 (the program's, whatever Bioseqs NCBI's scope finds).
    query_width: u32,
    subject_width: u32,
    /// TBLASTX (`eTranslateNucToNucAlignment`, blast_format.cpp:651): the HSPs go into the groups
    /// of their query frames and are added with `fForceTranslation`.
    translate_nuc_to_nuc: bool,
    /// Whether the query's Bioseq is a protein (`IsProtein`, `CAlnMixSeq::m_IsAA`): the
    /// program's query's. A query row of `other_queries` has its own (`Hsps::hsp`).
    query_protein: bool,
    /// The length of the query's record (`GetBioseqLength` of the query's Bioseq) in a section of
    /// a translated query (given to `of_translated_query` and `of_translated_nucleotides`), of
    /// which `s_GetFrame` takes the frame of a minus-strand query row (`prepare_rows`); 0 in the
    /// other sections, whose query rows are not of width 3 on the minus strand.
    query_length: usize,
    /// Whether the subjects' Bioseqs are proteins as the program's are: each HSP's
    /// `Hsp::subject_protein` unless NCBI's scope finds another's (`subject_proteins`).
    subject_protein: bool,
    /// Whether NCBI's scope finds each subject's Bioseq a protein, by subject index
    /// (`set_subject_proteins`; empty where none was read, and a subject past it has
    /// `subject_protein`): its HSPs' `Hsp::subject_protein`, and the `Hsp::query_protein` of a
    /// query row that is a subject's Bioseq (`query_rows`).
    subject_proteins: Vec<bool>,
    /// The query rows (by `Hsp::query`) whose Bioseqs are not of the molecule of the program's
    /// query rows, each with whether it is a protein: a search's PSSM query of the molecule
    /// `other` (`pairwise::UnreadableQuery`, `set_query_unreadable`), a protein query Bioseq that
    /// a BLASTN archive's Seq-align id finds, one that is not a protein (a nucleotide sequence or
    /// the molecule `other`) that a BLASTP archive's finds (`set_other_query_row`), and a translated
    /// program's query whose Bioseq NCBI's scope finds of the other molecule: a protein under BLASTX
    /// and TBLASTX, none under TBLASTN (a record of the archive's database that carries the query's
    /// Seq-id, or a query Bioseq of another molecule; `set_other_query_rows`). Each gives its rows'
    /// `Hsp::query_protein` (`Hsps::hsp`), by which the merge sets the rows' widths
    /// (`aln_mix::merge`). Such a BLASTX protein is read at width 1 only where the merge sets the
    /// widths (a minus frame, added with `fForceTranslation`); in a plus frame of protein subjects
    /// the merge keeps the Dense-seg's width 3 and gives a Dense-seg with no widths.
    other_queries: Vec<(SeqKey, bool)>,
    /// The program run, in LOSAT's words, of the report of a section with a query row of the
    /// molecule `other` with protein letters (`set_unreadable_program`), whose merge failures are
    /// refused in its name (`merge_error`, `MergeOf::PssmOther`); `None` for any other section.
    unreadable_program: Option<Box<str>>,
}

impl Default for Hsps {
    /// The HSPs of a section of untranslated protein rows (BLASTP).
    fn default() -> Self {
        Self {
            segments: Vec::new(),
            wide_subjects: WidePositions::default(),
            hsps: Vec::new(),
            query_rows: Vec::new(),
            copies: Vec::new(),
            query_bioseq: None,
            query_subjects: Vec::new(),
            query_width: 1,
            subject_width: 1,
            translate_nuc_to_nuc: false,
            query_protein: true,
            query_length: 0,
            subject_protein: true,
            subject_proteins: Vec::new(),
            other_queries: Vec::new(),
            unreadable_program: None,
        }
    }
}

impl Hsps {
    /// The HSPs of a section whose subjects are nucleotides translated against a protein query
    /// (TBLASTN).
    pub(crate) fn of_translated_subjects() -> Self {
        Self {
            subject_width: 3,
            subject_protein: false,
            ..Self::default()
        }
    }

    /// The HSPs of a section whose query is a nucleotide sequence translated against protein
    /// subjects (BLASTX): grouped by the query's frame. `query_length` is the length of the
    /// query's record, the one that its HSPs' rows are made in
    /// (`seqalign::translated_row_segments`).
    pub(crate) fn of_translated_query(query_length: usize) -> Self {
        Self {
            query_width: 3,
            query_protein: false,
            query_length,
            ..Self::default()
        }
    }

    /// The HSPs of a section of nucleotide sequences translated on both sides (TBLASTX): grouped by
    /// the query's frame and added with `fForceTranslation`. `query_length` is the length of the
    /// query's record, the one that its HSPs' rows are made in
    /// (`seqalign::translated_row_segments`).
    pub(crate) fn of_translated_nucleotides(query_length: usize) -> Self {
        Self {
            query_width: 3,
            subject_width: 3,
            translate_nuc_to_nuc: true,
            query_length,
            ..Self::of_nucleotides()
        }
    }

    /// The HSPs of a section of untranslated nucleotide rows (BLASTN).
    pub(crate) fn of_nucleotides() -> Self {
        Self {
            query_protein: false,
            subject_protein: false,
            ..Self::default()
        }
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.hsps.is_empty()
    }

    /// Adds an HSP whose query row is the sequence `query` (`Hsp::query`; `SeqKey::Query` in the
    /// search programs) and of subject `subject`, its Dense-seg's `starts` (two per segment, the
    /// query's then the subject's, `-1` for a gap: the stored cells of
    /// `report::serial::seqalign::Segments::stored_starts`) and `lens`, each start moved by
    /// `query_offset` and `subject_offset` (the remaps of the ranges, `RemapToQueryLoc` and
    /// `s_RemapToSubjectLoc`), and its rows' `strands`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn push_dense_seg(
        &mut self,
        query: SeqKey,
        subject: u32,
        starts: StoredStarts<'_>,
        lens: &[i32],
        query_offset: u32,
        subject_offset: u64,
        strands: HspStrands,
    ) {
        if query != SeqKey::Query || !self.query_rows.is_empty() {
            self.query_rows.resize(self.hsps.len(), SeqKey::Query);
            self.query_rows.push(query);
        }
        // A query start is NCBI's `TSeqPos`: its low 32 bits (as `seqalign_read::row_pos`), moved
        // in `TSeqPos` arithmetic. A subject start is its value, stored by `narrow` (so `Segment`
        // stays 20 bytes; one that 32 bits do not hold in `wide_subjects`).
        let query_pos =
            |start: SubjectPos| (start >= 0).then(|| (start as u32).wrapping_add(query_offset));
        let seg_base = self.segments.len();
        let wide_subjects = &mut self.wide_subjects;
        self.segments
            .extend(starts.pairs().zip(lens).enumerate().map(
                |(idx, ([query_start, subject_start], &len))| Segment {
                    query: query_pos(query_start),
                    subject: (subject_start >= 0).then(|| {
                        wide_subjects.encode(seg_base + idx, subject_start as u64 + subject_offset)
                    }),
                    len: len as u32,
                },
            ));
        self.hsps.push(HspMeta {
            subject,
            end: self.segments.len(),
            strands,
        });
    }

    /// Gives the last HSP's own subject `own`, a copy of the record whose Bioseq its subject
    /// (`push_dense_seg`) names. The merge keeps the copies' rows together as one Bioseq's, and
    /// each row, which holds one HSP (`fQuerySeqMergeOnly`), is that copy's: it shows the masks of
    /// its own database.
    pub(crate) fn set_copy(&mut self, own: u32) {
        let before = self.copies.len();
        (self.copies).extend(self.hsps[before..].iter().map(|meta| meta.subject));
        *self.copies.last_mut().expect("an HSP") = own;
    }

    /// The own subject of HSP `index` (`set_copy`); `None` in a section where every HSP's is its
    /// Bioseq's.
    fn copy(&self, index: usize) -> Option<u32> {
        (!self.copies.is_empty())
            .then(|| (self.copies.get(index).copied()).unwrap_or(self.hsps[index].subject))
    }

    /// Marks subject `subject` as the query's own Bioseq (`query_bioseq`).
    pub(crate) fn set_query_bioseq(&mut self, subject: u32) {
        self.query_bioseq = Some(subject);
    }

    /// Adds the aligned subject `subject`, whose Bioseq is the query's own (`query_subjects`).
    pub(crate) fn add_query_subject(&mut self, subject: u32) {
        if !self.query_subjects.contains(&subject) {
            self.query_subjects.push(subject);
        }
    }

    /// Each HSP's subject key (`push_dense_seg`) and the subject marked as the query's own Bioseq
    /// (`query_bioseq`), for the tests of the callers' keys.
    #[cfg(test)]
    pub(crate) fn subject_keys(&self) -> (Vec<u32>, Option<u32>) {
        (
            self.hsps.iter().map(|meta| meta.subject).collect(),
            self.query_bioseq,
        )
    }

    /// Marks the query as one whose letters NCBI's display cannot read in the report of the
    /// search program `program` (in LOSAT's words, as `PSIBLAST`; `set_unreadable_program`): a
    /// PSSM query of the molecule `other` (`pairwise::UnreadableQuery`), whose Dense-seg rows are
    /// those of a protein query and whose Bioseq is not a protein (`other_queries`).
    pub(crate) fn set_query_unreadable(&mut self, program: &str) {
        self.set_other_query_row(SeqKey::Query, false);
        self.set_unreadable_program(program);
    }

    /// Has the refusal of a failed merge of the section name the program run `program`
    /// (`unreadable_program`): a query row is of the molecule `other` with protein letters
    /// (`blast_formatter::pairwise::pssm_other`). blast_formatter, whose sections mark such rows
    /// as every other query row (`set_other_query_rows`), asks it in its checks before the
    /// object's first byte (`refuse_other_row_merge`, `merge_stop`), in the words of the
    /// searches' writer.
    pub(crate) fn set_unreadable_program(&mut self, program: &str) {
        self.unreadable_program = Some(program.into());
    }

    /// Sets the molecules of the Bioseqs that NCBI's scope finds for the section's query rows and
    /// subjects (`found`, `OfQuery::molecules`): marks the query rows of the other molecule
    /// (`set_other_query_rows`), with the program that a refusal of them names
    /// (`set_unreadable_program`), and sets the subjects' (`set_subject_proteins`) where the
    /// report's sequences tell; the rest keep the program's. Called after the section's HSPs are
    /// added: it marks the query rows that they have.
    pub(crate) fn set_found(&mut self, found: FoundMolecules<'_>) {
        if let Some(subjects) = found.subjects {
            self.set_subject_proteins(subjects);
        }
        if !found.other_rows.is_empty() {
            self.set_other_query_rows(|query| {
                found
                    .other_rows
                    .iter()
                    .find(|&&(key, _)| key == query)
                    .map(|&(_, protein)| protein)
            });
        }
        if let Some(program) = found.unreadable {
            self.set_unreadable_program(program);
        }
    }

    /// Marks the Bioseq of the query rows `query` (`Hsp::query`) as of the other molecule than
    /// the section's rows (`other_queries`), a protein if `protein`: blast_formatter's
    /// untranslated Seq-aligns whose query id finds a query Bioseq of the molecule that the
    /// subjects or the section's rows are not, and a translated program's query whose Bioseq NCBI's
    /// scope finds of the other molecule than the program's (a protein's minus rows are read
    /// reversed without complement: `ReportSequences::other_query_rows`, `OfQuery::is_protein`).
    /// TBLASTN's that is no protein is shown at width 1 with nucleotide subjects, and TBLASTX's
    /// protein is not merged with a nucleotide subject (`aln_mix::Mix::add`). The merge reads BLASTX's such
    /// query at width 1 only where it sets the widths (a minus frame, `fForceTranslation`); a plus
    /// frame of protein subjects keeps the Dense-seg's width 3 and has a Dense-seg with no widths.
    /// A row has one mark, the last one set.
    pub(crate) fn set_other_query_row(&mut self, query: SeqKey, protein: bool) {
        match self.other_queries.iter_mut().find(|(row, _)| *row == query) {
            Some((_, marked)) => *marked = protein,
            None => self.other_queries.push((query, protein)),
        }
    }

    /// Marks each query row of the HSPs (`query_rows`) for which `other` tells that its Bioseq
    /// is of the other molecule, a protein or not (`set_other_query_row`).
    /// A section of one query row (`query_rows` empty) asks `other` once and collects nothing.
    pub(crate) fn set_other_query_rows(&mut self, other: impl Fn(SeqKey) -> Option<bool>) {
        if self.query_rows.is_empty() {
            if self.hsps.is_empty() {
                return;
            }
            if let Some(protein) = other(SeqKey::Query) {
                self.set_other_query_row(SeqKey::Query, protein);
            }
            return;
        }
        for query in self.query_rows() {
            if let Some(protein) = other(query) {
                self.set_other_query_row(query, protein);
            }
        }
    }

    /// The query rows of the HSPs, each once, in their order (`Hsp::query`; the query's alone
    /// while `query_rows` is empty, as in the search programs).
    pub(crate) fn query_rows(&self) -> Vec<SeqKey> {
        if self.query_rows.is_empty() {
            return if self.hsps.is_empty() {
                Vec::new()
            } else {
                vec![SeqKey::Query]
            };
        }
        let mut keys = Vec::new();
        for index in 0..self.hsps.len() {
            let key = self.hsp(index).query;
            if !keys.contains(&key) {
                keys.push(key);
            }
        }
        keys
    }

    /// Sets each HSP's `Hsp::subject_protein` (and the `Hsp::query_protein` of a query row that is
    /// a subject's Bioseq) to whether NCBI's scope finds its subject's Bioseq a protein (`found`,
    /// by subject index: `ReportSequences::subject_proteins`; a subject past it keeps the
    /// program's). A Bioseq the scope finds for a subject's id (`blast_formatter`'s
    /// archive: a database's or a Bioseq record's of another molecule than the program's) gives
    /// its own molecule to `CAlnMixSeq::m_IsAA`.
    pub(crate) fn set_subject_proteins(&mut self, found: &[bool]) {
        self.subject_proteins.clear();
        self.subject_proteins.extend_from_slice(found);
    }

    /// Whether a subject's Bioseq that NCBI's scope finds is of the other molecule than the
    /// program's subjects (`subject_proteins`: a query found in a TBLASTN, BLASTX or RPSTBLASTN
    /// subject's place), with whether it is a protein: its rows' width is its molecule's in the
    /// merge, not its Dense-seg rows' (`aln_mix::merge`, `merge_stop`). Only the subjects that the
    /// section merges count, those of its HSPs (and a subject's Bioseq on a query row,
    /// `query_rows`), not every subject that `subject_proteins` lists: one past the aligned
    /// subjects, or without a Bioseq (which the sections leave out, `pairwise::section_hsps`), is
    /// not in the merge (line RG-KB X7-3 PR-D review D7 NIT-B).
    fn found_other_subject(&self) -> Option<bool> {
        if self.subject_proteins.is_empty() {
            return None;
        }
        let other = |subject: u32| {
            let protein = self.subject_is_protein(subject);
            (protein != self.subject_protein).then_some(protein)
        };
        self.hsps
            .iter()
            .find_map(|meta| other(meta.subject))
            .or_else(|| {
                self.query_rows.iter().find_map(|key| match *key {
                    SeqKey::Subject(subject) => other(subject),
                    _ => None,
                })
            })
    }

    /// Whether the query's own Bioseq is one of the section's subjects (`query_bioseq`, or a query
    /// row of a subject's Bioseq, `query_rows`): the merge then keeps both rows of its HSPs on one
    /// sequence (`aln_mix` module doc), where it can stop (`merge_stop`).
    fn has_own_bioseq(&self) -> bool {
        self.query_bioseq.is_some()
            || self
                .query_rows
                .iter()
                .any(|query| matches!(query, SeqKey::Subject(_)))
    }

    /// Whether NCBI's scope finds subject `subject`'s Bioseq a protein (`subject_proteins`).
    #[inline]
    fn subject_is_protein(&self, subject: u32) -> bool {
        self.subject_proteins
            .get(subject as usize)
            .copied()
            .unwrap_or(self.subject_protein)
    }

    /// HSP `index`.
    fn hsp(&self, index: usize) -> Hsp<'_> {
        let meta = self.hsps[index];
        let start = index
            .checked_sub(1)
            .map_or(0, |before| self.hsps[before].end);
        let query = self.query_rows.get(index).copied().unwrap_or(SeqKey::Query);
        let other = self
            .other_queries
            .iter()
            .find(|&&(other, _)| other == query)
            .map(|&(_, protein)| protein);
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
        // A row of another query (`SeqKey::Row`) not marked in `other_queries` reads the program's
        // query molecule, as `OfQuery::is_protein` does, not this section's query's: NCBI's
        // `m_IsAA` of such a row is its own Bioseq's (blast_formatter's
        // `QueryEntry::found_protein`), which differs from the program's only where a location row
        // names a database sequence of the other kind (not probed; line RG-KB item X7-3 PR-D
        // review D1b NIT-2).
        let query_protein = match (other, query) {
            (Some(protein), _) => protein,
            (None, SeqKey::Query | SeqKey::Row(_)) => self.query_protein,
            (None, SeqKey::Subject(run)) => self.subject_is_protein(run),
        };
        Hsp {
            query,
            query_protein,
            subject: meta.subject,
            seg_base: start,
            segments: &self.segments[start..meta.end],
            wide_subjects: &self.wide_subjects,
            strands: meta.strands,
            subject_protein: self.subject_is_protein(meta.subject),
        }
    }

    /// The HSPs of each frame group, by index (`k_FrameConversion`: +1, +2, +3, -1, -2, -3): the
    /// group of the query's frame when the query is translated (BLASTX: the Dense-seg's first
    /// width is 3; TBLASTX: `eTranslateNucToNucAlignment`), else the first group.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2006-2041
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-450
    /// The query's first Std-seg holds the HSP's first letter on the query's strand: its frame is
    /// that of the HSP in the query's record (`HspStrands::query_frame`, which the program gives),
    /// except for a query row of neither strand, which is shown in a plus frame and grouped under
    /// the minus frame of its first segment's stop, in no group where that is 0 (past the Bioseq's
    /// end, `HspStrands::strandless_query`).
    /// A BLASTX Dense-seg without widths (`HspStrands::no_widths`, an HSP of length 0) is in the
    /// first group (the `else` above).
    fn groups(&self) -> [Vec<usize>; K_NUM_FRAME] {
        let mut groups: [Vec<usize>; K_NUM_FRAME] = Default::default();
        let by_frame = self.query_width == 3 || self.translate_nuc_to_nuc;
        for (index, meta) in self.hsps.iter().enumerate() {
            let strands = meta.strands;
            let group = if !by_frame || (strands.no_widths && !self.translate_nuc_to_nuc) {
                Some(0)
            } else {
                match strands.query_frame {
                    1 => Some(0),
                    2 => Some(1),
                    3 => Some(2),
                    -1 => Some(3),
                    -2 => Some(4),
                    -3 => Some(5),
                    _ => None,
                }
            };
            if let Some(group) = group {
                groups[group].push(index);
            }
        }
        groups
    }

    /// The flag that `DisplaySeqalign` adds HSP `strands`' Dense-seg with (`AddFlags::of`): its
    /// first width is the query's, 1 where it has no widths (`HspStrands::no_widths`, added with
    /// `fPreserveRows`).
    fn add_flags(&self, strands: HspStrands) -> AddFlags {
        let first_width = if strands.no_widths {
            1
        } else {
            self.query_width
        };
        AddFlags::of(self.translate_nuc_to_nuc, first_width, strands.query_minus)
    }
}

/// `k_NumFrame`, the frame groups of a section (showalign.cpp:85-86).
const K_NUM_FRAME: usize = 6;

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:86
const K_FRAME_CONVERSION: [&str; K_NUM_FRAME] = ["+1", "+2", "+3", "-1", "-2", "-3"];

/// The add flags that `DisplaySeqalign` gives `CAlnMix::Add` (`Hsps::add_flags`): `fPreserveRows`
/// (0x04), or `fForceTranslation` (0x02, also as the value of the merge flag `fNegativeStrand`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AddFlags {
    PreserveRows,
    ForceTranslation,
}

impl AddFlags {
    /// The flag that `DisplaySeqalign` adds a Dense-seg with: `fForceTranslation` under TBLASTX
    /// (`translate_nuc_to_nuc`, `eTranslateNucToNucAlignment`); `fNegativeStrand` for one whose
    /// first width is 3 (`first_width`, 1 where it has no widths) and whose first strand is minus
    /// (`first_minus`): a BLASTX HSP in a minus query frame. `fNegativeStrand` is a merge flag: as
    /// an add flag it is `fForceTranslation`. Any other is added with `fPreserveRows`. The one rule
    /// for the merged section's HSPs (`Hsps::add_flags`) and for the rows that `blast_formatter`
    /// reads of the view's Seq-aligns (a self-hit has a row of its own only where it is added with
    /// `fPreserveRows`, `CAlnMixSequences::Add`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2061-2072
    /// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmix.hpp:69-103
    pub(crate) fn of(translate_nuc_to_nuc: bool, first_width: u32, first_minus: bool) -> AddFlags {
        if translate_nuc_to_nuc || (first_width == 3 && first_minus) {
            AddFlags::ForceTranslation
        } else {
            AddFlags::PreserveRows
        }
    }
}

/// A gap's start in [`Denseg::starts`] (NCBI's -1).
pub(super) const DENSEG_GAP: u32 = NARROW_NONE;

/// The merged Dense-seg of a section (`x_CreateDenseg`): the sequence of each row (the query
/// first), each segment's length and each segment's starts (`starts[segment * rows + row]`, as
/// `subject_pos::narrow` stores them: `DENSEG_GAP` where the row has no letters, a start that
/// 32 bits do not hold in `wide`), each row's strand (`plus`) and, in a section of translated
/// subjects, each row's width (`widths`, empty otherwise: 1).
pub(crate) struct Denseg {
    ids: Vec<SeqKey>,
    lens: Vec<u32>,
    starts: Vec<u32>,
    /// The starts that 32 bits do not hold, by cell (empty for every ordinary input).
    wide: WidePositions,
    plus: Vec<bool>,
    widths: Vec<u32>,
}

/// Outfmt 0's `CAlnVec` of one HSP (`CDisplaySeqalign::x_GetAlnVecForSeqalign`, without an
/// anchor: outfmt 0 has no `eMasterAnchored`): the HSP's own Dense-seg of two rows, the query's
/// and the subject's, each row's alignment range (`GetSeqAlnRange`) and its first and last
/// position on each line of `-line_length` columns (`scrn_lefts` and `scrn_rights` of
/// `GetWholeAlnSeqString`, `aln_vec::AlnMap::screen_coords`), which `report::pairwise` prints.
/// Kept from HSP to HSP to reuse its vectors (`report::pairwise` keeps one per thread).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1823-1861
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:979-992
/// (`CreateTranslatedDensegFromNADenseg`)
/// The HSP's segments are those of its Seq-align (`report::serial::seqalign`: the starts in the
/// records, the lengths in residues, `CreateDensegFromStdseg`'s for a Std-seg) with the strands
/// that `s_CollectSeqAlignData` gives them, the Dense-seg's (`CAlnMap::IsPositiveStrand` reads a
/// row's strand of the first segment, alnmap.hpp:599-603, cited at `AlnMap::width`). TBLASTX's
/// Std-seg of two nucleotide rows becomes one of widths 3 with the lengths in residues
/// (`CreateTranslatedDensegFromNADenseg`), which the segments already have. The Dense-diag of an
/// ungapped BLASTN HSP (`CreateDensegFromDendiag`) is the Dense-seg of its one segment.
pub(crate) struct HspAlnVec {
    ds: Denseg,
    map: aln_vec::MapBuffers,
    rows: [HspRow; 2],
    aln_stop: u32,
}

/// A row of an `HspAlnVec`: `scrn_lefts` and `scrn_rights` (`TSeqPosList`, whose fronts are
/// read and popped a line at a time: the entries of line `k` are the `k`-th, `HspAlnVec::line`),
/// as pairs, and `GetSeqAlnRange`.
#[derive(Default)]
struct HspRow {
    /// Line `k`'s left and right, cells `2 * k` and `2 * k + 1`, each in 4 bytes as dev's `u32`
    /// pairs by the one owner [`subject_pos::narrow`](crate::core::subject_pos::narrow) (a
    /// position of 2^32 - 2 or more, but NCBI's -1, in `wide`): a reused scratch keeps the
    /// capacity of the longest HSP it held, 8 bytes a line.
    screens: Vec<[u32; 2]>,
    /// The positions of `screens` that 32 bits do not hold, by cell: empty for every ordinary
    /// input, cleared with the cells.
    wide: WidePositions,
    range: (i64, i64),
}

impl Default for HspAlnVec {
    fn default() -> Self {
        Self {
            // The rows' sequences, which `set` keeps.
            ds: Denseg::new_pair([SeqKey::Query, SeqKey::Subject(0)]),
            map: aln_vec::MapBuffers::default(),
            rows: Default::default(),
            aln_stop: 0,
        }
    }
}

/// An error that NCBI's outfmt 0 code reaches only with input that a BLAST search does not make.
fn pairwise_internal(what: &str) -> io::Error {
    io::Error::other(format!(
        "LOSAT internal error in the pairwise report: {what}"
    ))
}

impl HspAlnVec {
    /// Makes the `CAlnVec` of the HSP whose Seq-align has the segments `starts` (two per
    /// segment, the query's then the subject's, `-1` for a gap), `lens` (in residues) and
    /// `strands` (two per segment, `report::serial::seqalign::Segments`), its rows of widths
    /// `widths` (the query's and the subject's: 3 for a row of nucleotides translated against
    /// proteins, `CreateDensegFromStdseg`; `[1, 1]` for a Dense-seg without widths), and its rows'
    /// per-line coordinates for lines of `line_length` columns (`m_LineLen` cast to `int`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1281-1283
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1272
    pub(crate) fn set(
        &mut self,
        starts: StoredStarts<'_>,
        lens: &[i32],
        strands: &[crate::report::serial::seqalign::Strand],
        widths: [u32; 2],
        line_length: usize,
    ) -> io::Result<()> {
        use crate::report::serial::seqalign::Strand;
        let count = starts.cells.len();
        if count != 2 * lens.len() || strands.len() != count || lens.is_empty() {
            return Err(pairwise_internal(
                "an HSP's segments are not a Dense-seg of two rows",
            ));
        }
        let first = [strands[0], strands[1]];
        let reverse = first[0] == Strand::Minus && widths[0] != 3;
        self.ds.set_pair(
            starts,
            lens.iter().map(|&len| len as u32),
            first,
            widths,
            reverse,
        );
        let map = AlnMap::new_in(&self.ds, &mut self.map).map_err(pairwise_internal)?;
        for (row, data) in self.rows.iter_mut().enumerate() {
            let HspRow {
                screens,
                wide,
                range,
            } = data;
            screens.clear();
            wide.clear();
            map.screen_coords(row, line_length as u32, |left, right| {
                let cell = 2 * screens.len();
                screens.push([wide.encode(cell, left), wide.encode(cell + 1, right)]);
            })?;
            *range = map.seq_aln_range(row);
        }
        self.aln_stop = map.aln_stop();
        Ok(())
    }

    /// `GetAlnStop()` of the HSP (`x_DisplayRowData`'s `aln_stop`): `u32::MAX` for an HSP of
    /// length 0 (BLASTX's empty rows), whose lines up to `aln_stop` cast to `int` are none.
    pub(crate) fn aln_stop(&self) -> u32 {
        self.aln_stop
    }

    /// The alignment columns of the query's positions `from..=to` (0-based) on row `row`, a row
    /// whose Seq-id matches the query's (`x_GetQueryFeatureList` of that row, plus strand: the
    /// query's row, or a subject's of the query's Seq-id, `RowDecoration::subject_feature`): the
    /// positions clipped to the row's range and taken to the alignment's columns
    /// (`GetAlnPosFromSeqPos` without a direction, -1 outside the row's range), `None` where the
    /// last is before the first. A first column of -1 (the positions start right of the row's
    /// range) is none too, as the query-anchored rows' (`query_feature_columns`): there NCBI
    /// writes one byte before its feature's string (`x_SetFeatureInfo`), undefined behaviour
    /// (NCBI BLAST+ 2.17.0 aborted in our runs, on a row of 65 columns): an approved exception,
    /// PD-LOSAT-NCBI-DEFECTS exception #2276. A minus-strand row has none: PHI-BLAST's sequences
    /// are proteins.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4352-4389
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2962-2964
    /// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:527-541
    pub(crate) fn feature_columns(&self, row: usize, from: u32, to: u32) -> Option<(usize, usize)> {
        let ds = &self.ds;
        if !ds.plus.get(row).copied().unwrap_or(true) {
            return None;
        }
        // The row's segments: (start, length, first column).
        let mut column = 0u32;
        let mut segments = Vec::with_capacity(ds.lens.len());
        for (seg, &len) in ds.lens.iter().enumerate() {
            let start = ds.raw_start(row, seg);
            if start >= 0 {
                segments.push((start as u32, len, column));
            }
            column += len;
        }
        let (&(first, _, _), &(last_start, last_len, _)) = (segments.first()?, segments.last()?);
        let (seq_start, seq_stop) = (first, last_start + last_len - 1);
        let aln_pos = |pos: u32| {
            segments
                .iter()
                .find(|&&(start, len, _)| start <= pos && pos < start + len)
                .map_or(-1, |&(start, _, column)| i64::from(column + pos - start))
        };
        let aln_from = aln_pos(from.max(seq_start));
        let aln_to = aln_pos(to.min(seq_stop));
        (0 <= aln_from && aln_from <= aln_to).then_some((aln_from as usize, aln_to as usize))
    }

    /// Row `row` on line `line` (0 for the first), of columns `from..=to`: its first and last
    /// position there (`seqStarts[row].front()`, `seqStops[row].front()`, 0-based) when the row
    /// meets the line (`hasSequence`), `None` otherwise. Every line pops each row's fronts
    /// (`pop_front`), so the fronts of line `line` are the row's `line`-th entries.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1497-1504,1544-1549
    /// (A row has an entry for each line: its screens are at most as wide as the lines.)
    #[inline(always)]
    pub(crate) fn line(
        &self,
        row: usize,
        line: usize,
        from: i64,
        to: i64,
    ) -> io::Result<Option<(u64, u64)>> {
        let data = &self.rows[row];
        let (row_from, row_to) = data.range;
        if !(from <= row_to && row_from <= to) {
            return Ok(None);
        }
        match data.screens.get(line) {
            Some(&[left, right]) => Ok(Some((
                data.wide.decode(2 * line, left),
                data.wide.decode(2 * line + 1, right),
            ))),
            None => Err(pairwise_internal("a row has no coordinates for a line")),
        }
    }
}

impl Denseg {
    /// The start of `row` in segment `seg` (`-1` for a gap).
    #[inline(always)]
    pub(super) fn raw_start(&self, row: usize, seg: usize) -> i64 {
        let cell = seg * self.ids.len() + row;
        self.wide.decode(cell, self.starts[cell]) as i64
    }

    /// Full 64-bit starts (`starts[seg * rows + row]`, `-1` for a gap), for tests.
    #[cfg(test)]
    pub(super) fn full_starts(&self) -> Vec<SubjectPos> {
        let num_rows = self.ids.len();
        let mut out = Vec::with_capacity(self.starts.len());
        for seg in 0..self.lens.len() {
            for row in 0..num_rows {
                out.push(self.raw_start(row, seg));
            }
        }
        out
    }

    /// Sets this Dense-seg of two rows (its ids kept, its vectors reused) to the segments'
    /// `starts` (two per segment, row 0's then row 1's, -1 for a gap; the cells and side list of
    /// the table that holds them, a Dense-seg's or an HSP's segments', which this copies) and
    /// `lens`, the rows' widths `widths` (none where `[1, 1]`) and each row's strand (`strands`,
    /// the segment's that `CAlnMap` reads: `IsPositiveStrand` is any strand but minus), reversed
    /// by `CDense_seg::Reverse` where `reverse` (the caller's rule: the pairwise report reverses
    /// an HSP whose query strand is minus and is not translated, `HspAlnVec::set`; the tabular
    /// formats a Dense-seg that is not translated and whose first strand is minus,
    /// tabular.cpp:943-952, `pair`). The one builder of both paths' Dense-segs.
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:643-680
    pub(crate) fn set_pair(
        &mut self,
        starts: StoredStarts<'_>,
        lens: impl IntoIterator<Item = u32>,
        strands: [crate::report::serial::seqalign::Strand; 2],
        widths: [u32; 2],
        reverse: bool,
    ) {
        self.lens.clear();
        self.lens.extend(lens);
        // The starts' cells as their table stores them (`subject_pos::narrow`: -1 is
        // `DENSEG_GAP`); a start below -1, held in the side list, is a gap here too.
        starts.copy_into(&mut self.starts, &mut self.wide);
        if !self.wide.is_empty() {
            self.wide.negatives_to_none(&mut self.starts);
        }
        self.widths.clear();
        if widths != [1, 1] {
            self.widths.extend(widths);
        }
        if reverse {
            self.reverse();
        }
        self.plus.clear();
        self.plus.extend(pair_plus(strands, reverse));
    }

    /// The Dense-seg of two rows, the sequences `keys`, of the rows' widths `widths`
    /// (`set_pair`): the archive path's (`report::tabular_seqalign`).
    pub(crate) fn pair(
        keys: [SeqKey; 2],
        starts: StoredStarts<'_>,
        lens: &[u32],
        strands: [crate::report::serial::seqalign::Strand; 2],
        widths: [u32; 2],
        reverse: bool,
    ) -> Self {
        let mut ds = Denseg::new_pair(keys);
        ds.set_pair(starts, lens.iter().copied(), strands, widths, reverse);
        ds
    }

    /// An empty Dense-seg of two rows, the sequences `keys`, which `set_pair` fills: the one that
    /// a report keeps from HSP to HSP to reuse its vectors (`HspAlnVec`, the tabular formats'
    /// `report::tabular_seqalign::RowBuffers`, blast_formatter's pairwise and structured HSPs).
    pub(crate) fn new_pair(keys: [SeqKey; 2]) -> Self {
        Denseg {
            ids: keys.to_vec(),
            lens: Vec::new(),
            starts: Vec::new(),
            wide: WidePositions::default(),
            plus: Vec::new(),
            widths: Vec::new(),
        }
    }

    /// `CDense_seg::Reverse`: the segments in the other order, each row on the other strand
    /// (here the rows' strands are the caller's, `set_pair`).
    ///
    /// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:661-680
    fn reverse(&mut self) {
        let dim = self.ids.len();
        self.lens.reverse();
        let num_segs = self.lens.len();
        for seg in 0..num_segs / 2 {
            for row in 0..dim {
                self.starts
                    .swap(seg * dim + row, (num_segs - 1 - seg) * dim + row);
            }
        }
        self.wide
            .move_cells(|cell| (num_segs - 1 - cell / dim) * dim + cell % dim);
    }
}

/// Whether each row of a Dense-seg of two rows whose first segment's strands are `strands` is on
/// the plus strand (not minus), the Dense-seg reversed where `reverse` (`CDense_seg::Reverse`
/// flips each strand: `Denseg::set_pair`).
pub(crate) fn pair_plus(
    strands: [crate::report::serial::seqalign::Strand; 2],
    reverse: bool,
) -> [bool; 2] {
    use crate::report::serial::seqalign::Strand;
    strands.map(|strand| {
        let strand = if reverse { strand.reversed() } else { strand };
        strand != Strand::Minus
    })
}

/// What a program gives the section about its sequences.
pub(crate) trait Sequences {
    /// Appends the letters `from..=to` (0-based, in the records) of `seq`'s plus strand as the
    /// report reads them (the IUPAC letters of the Bioseq's sequence vector, upper case,
    /// `CAlnVec::x_GetSeqVector`): residues of a protein, nucleotides of a nucleotide sequence,
    /// which `aln_vec::AlnMap::seq_string` reverse-complements or translates for a row.
    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>);

    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:287-313
    /// The size of `seq`'s sequence vector where a row can read past its end, which
    /// `aln_vec::AlnMap::seq_string` then reads as `GetSeqString` does
    /// (`row_letters::seq_string_range`): a database subject whose rows show another sequence's
    /// letters (a holder shorter than the subject, line DBID hr-2), `blast_formatter`'s subjects
    /// (the Bioseq that NCBI's scope finds for a subject's Seq-id, which can be shorter than its
    /// rows; its query-anchored subjects, `ReportSequences::subject_size`) and queries (a
    /// database record now shorter than the one searched, `ReportSequences::query_size`), the
    /// tabular formats' rows. `None` where every row lies in its sequence.
    fn size(&self, _seq: SeqKey) -> Option<u64> {
        None
    }

    /// Whether `seq` is a protein sequence: on a minus-strand row NCBI's `CSeqVector` reverses
    /// protein letters without nucleotide complementing (`seq_vector_ci.cpp`).
    // NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:318-335
    fn is_protein(&self, _seq: SeqKey) -> bool {
        false
    }

    /// The genetic code of a translated row (`CAlnVec::SetGenCode`, showalign.cpp:2100-2101): the
    /// query's `m_MasterGeneticCode` for row 0 (`master`), the database's `m_SlaveGeneticCode` for
    /// every other row, whatever its sequence (a row of the query other than row 0 too: BLASTX's
    /// query rows of HSPs of length 0, TBLASTX's rows of a query record that is also a subject).
    /// `None`: a code NCBI's table does not have, BLASTX's database code 0
    /// (`CBlastOptionsLocal::SetProgram` clears it for a protein database), on which a
    /// translation throws (`aln_vec::UnknownGeneticCode`).
    fn genetic_code(
        &self,
        _master: bool,
    ) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        None
    }

    /// Appends the label of `seq`'s rows (`x_FillSeqid` without `eShowBlastStyleId`).
    fn label(&self, seq: SeqKey, out: &mut Vec<u8>);

    /// Appends the masks of `seq`: the query's `TMaskedQueryRegions`, a subject's of
    /// `GetSubjectMasks` (inclusive, 0-based, in the records), each with its frame (`Mask`).
    fn masks(&self, seq: SeqKey, out: &mut Vec<Mask>);

    /// Whether the Seq-ids of `a`'s and `b`'s rows match (`CSeq_id::Match`,
    /// `seqid::relation::row_matches`), as `x_FillLocList` compares a mask's id (its sequence's)
    /// with a row's (`fill_loc_list`); true for one sequence.
    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool;

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2093-2110
    /// Where the display of the merged group `group` (its index in `K_FRAME_CONVERSION`) ends
    /// at a read of its rows' letters that throws (`GroupEnd`; `None`: none throws), which the
    /// group's `try` catches after its heading: in `x_PrepareRowData` (`GetWholeAlnSeqString` of
    /// each row on the group's map, `group_map`: no insertion's letters where it is anchored)
    /// NCBI writes nothing more of the group; at an insertion's read of a line, the lines before
    /// it (`write_decorated_section`). blast_formatter's archives can have one
    /// (`ReportSequences::group_end`); a search's rows always read.
    fn group_end(&self, _group: usize) -> Option<GroupEnd> {
        None
    }
}

/// A mask (`CSeqLocInfo`): its first and last position (inclusive, 0-based, in the record) and its
/// frame (`GetFrame`). A translated query's masks have the frame of the context they were made in
/// (`BLAST_ContextToFrame`: 1 to 3, -1 to -3, counted in the searched letters,
/// `Blast_GetSeqLocInfoVector`, blast_aux.cpp:930-959); every other mask has none
/// (`CSeqLocInfo::eFrameNotSet`, 0: BLASTN's query masks, blast_aux.cpp:892; a protein query's
/// context frame 0; the subjects' masks, seqinfosrc_seqvec.cpp:142, seqinfosrc_seqdb.cpp:118).
pub(crate) type Mask = (u32, u32, i8);

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-260
/// The molecules of the Bioseqs that NCBI's scope finds for a section's query rows and subjects
/// (`IsProtein`, `CAlnMixSeq::m_IsAA`), where they can be of another kind than the program's; the
/// default keeps the program's. The one input of the section's merge (`Hsps::set_found`) for the
/// report (`OfQuery::molecules`) and for the checks before it (`pairwise::translated_section_hsps`,
/// `pairwise::archive_section_hsps`).
#[derive(Clone, Copy, Default)]
pub(crate) struct FoundMolecules<'a> {
    /// The query rows of the other molecule (`ReportSequences::other_query_rows`), each with
    /// whether it is a protein.
    pub(crate) other_rows: &'a [(SeqKey, bool)],
    /// The program that the refusal of a failed merge names where one of `other_rows` is a query
    /// whose letters the display cannot read (`Hsps::set_unreadable_program`): blast_formatter's
    /// checks before the object's first byte give it, which refuse such a merge before the report.
    pub(crate) unreadable: Option<&'a str>,
    /// Whether each subject's is a protein, by subject index (`ReportSequences::subject_proteins`).
    pub(crate) subjects: Option<&'a [bool]>,
}

/// What a program's report gives the sections of its queries: [`Sequences`] by the query's and
/// the subjects' indices in the report (a subject's masks are those of its HSP list with the
/// query, `GetSubjectMasks` of the query's results).
pub(crate) trait ReportSequences: Sync {
    /// Whether subject `s_idx` is query `q_idx`'s own Bioseq (`Hsps::set_query_bioseq`).
    fn subject_is_query(&self, q_idx: usize, s_idx: u32) -> bool;
    fn query_letters(&self, q_idx: usize, from: u64, to: u64, out: &mut Vec<u8>);

    /// The letters `from..=to` of subject `s_idx` in query `q_idx`'s section: the Bioseq that
    /// NCBI's scope of that query gives for the subject's Seq-align id (a query's where it finds
    /// one, line RG item X7-3).
    fn subject_letters(&self, q_idx: usize, s_idx: u32, from: u64, to: u64, out: &mut Vec<u8>);

    /// The size of subject `s_idx`'s sequence vector in query `q_idx`'s section where its rows
    /// can read past its end (`Sequences::size`): blast_formatter's sections give it for every
    /// subject (a section of an archive that mixes the widths 1 and 3 reads a subject's rows at
    /// the other width).
    fn subject_size(&self, _q_idx: usize, _s_idx: u32) -> Option<u64> {
        None
    }

    /// The size of query `q_idx`'s sequence vector where its rows can read past its end
    /// (`Sequences::size`): blast_formatter's query read now from a database whose record is
    /// shorter than the one searched (line RG-F3 item 6i).
    fn query_size(&self, _q_idx: usize) -> Option<u64> {
        None
    }

    /// Whether the Bioseq that NCBI's scope of query `q_idx` finds for each subject's Seq-id is a
    /// protein, by subject index (`IsProtein`, `Hsps::set_subject_proteins`,
    /// `Sequences::is_protein`), where it can be of another kind than the program's subjects
    /// (`blast_formatter`'s archive: a database's or a query's Bioseq; BLASTX's search: a
    /// nucleotide query's Bioseq found for a protein database sequence, line RG item X7-3), read
    /// once per section; `None` where every subject is the program's (the HSPs and rows keep the
    /// program's molecule without a read).
    fn subject_proteins(&self, _q_idx: usize) -> Option<&[bool]> {
        None
    }

    fn query_label(&self, q_idx: usize, out: &mut Vec<u8>);

    /// The label of subject `s_idx`'s rows in query `q_idx`'s section (`x_FillSeqid` of the
    /// Bioseq that the scope of that query gives for its Seq-align id, as `subject_letters`).
    fn subject_label(&self, q_idx: usize, s_idx: u32, out: &mut Vec<u8>);
    fn query_masks(&self, q_idx: usize, out: &mut Vec<Mask>);
    fn subject_masks(&self, q_idx: usize, s_idx: u32, out: &mut Vec<Mask>);

    /// The sequence of the query row of query `q_idx`'s HSP `hsp` (its index in the report's
    /// hits, `Hsp::query`): the query's in the search programs.
    fn hsp_query(&self, _q_idx: usize, _hsp: crate::api::local_blast::HspIndex) -> SeqKey {
        SeqKey::Query
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    /// The query rows (`hsp_query`) of query `q_idx`'s HSPs whose Bioseq is of the other molecule
    /// than the subjects' or the section's rows' (`Hsps::set_other_query_row`), each with whether
    /// it is a protein: blast_formatter's BLASTN Seq-aligns whose query id finds a protein query
    /// Bioseq, BLASTP's that find a nucleotide one, TBLASTN's query whose Bioseq is no protein,
    /// TBLASTX's that is one, and BLASTX's that is one (its minus rows are read reversed without
    /// complement, and the merge reads its rows at width 1 only where it sets the widths, a minus
    /// frame added with `fForceTranslation`; a plus frame of protein subjects keeps the
    /// Dense-seg's width 3 and has a Dense-seg with no widths). None in the search programs, whose
    /// query is the program's (`FoundBioseq::of_query`).
    fn other_query_rows(&self, _q_idx: usize) -> &[(SeqKey, bool)] {
        &[]
    }

    /// The letters, label and masks of a query row of another sequence (`SeqKey::Row`), which
    /// only `hsp_query` gives.
    fn row_letters(&self, _row: u32, _from: u64, _to: u64, _out: &mut Vec<u8>) {}
    fn row_label(&self, _row: u32, _out: &mut Vec<u8>) {}
    fn row_masks(&self, _q_idx: usize, _row: u32, _out: &mut Vec<Mask>) {}
    /// The Seq-id of such a row in the Seq-aligns (the query id of its first Seq-align, which
    /// `CAlnMix` keeps for the sequence), which `Sequences::rows_match` compares.
    fn row_seq_id(&self, _row: u32) -> crate::report::seqid::SeqId<'_> {
        unreachable!("no query row of another sequence")
    }

    /// Whether the rows of two sequences whose Seq-ids match take each other's masks
    /// (`Sequences::rows_match`), as in NCBI BLAST+.
    fn rows_match_by_id(&self) -> bool {
        true
    }

    /// The Seq-id of query `q_idx` in the Seq-aligns (`FastaRecord::seq_id`), which its masks and
    /// its rows have (`Sequences::rows_match`).
    fn query_seq_id(&self, q_idx: usize) -> crate::report::seqid::SeqId<'_>;

    /// `Sequences::group_end` of query `q_idx`'s section: where the display of blast_formatter's
    /// groups ends at a read of their rows' letters that throws (its `LetterCache::display_end`,
    /// asked before the object's first byte); none in the searches.
    fn group_end(&self, _q_idx: usize, _group: usize) -> Option<GroupEnd> {
        None
    }

    /// The Seq-id of subject `s_idx` in the Seq-aligns: a `-subject` record's
    /// (`FastaRecord::seq_id`), a database sequence's Seq-align id (`ParsedSubject::alignment_id`),
    /// or `gnl|BL_ORD_ID|n` without parsed Seq-ids (`subject_seq_id`).
    fn subject_seq_id(&self, s_idx: u32) -> crate::report::seqid::SeqId<'_>;

    /// The genetic code of the query's translated row 0 (`Sequences::genetic_code`).
    fn query_genetic_code(&self) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        None
    }

    /// The genetic code of the translated rows after row 0, the database's
    /// (`Sequences::genetic_code`); `None` for BLASTX's code 0.
    fn subject_genetic_code(&self) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        None
    }
}

/// The [`Sequences`] of query `q_idx`'s section, a subject's key being its index.
pub(crate) struct OfQuery<'a> {
    sequences: &'a dyn ReportSequences,
    q_idx: usize,
    /// `ReportSequences::other_query_rows` and `subject_proteins`, read once for the section.
    found: FoundMolecules<'a>,
    /// The subject that is the query's own Bioseq (`Hsps::set_query_bioseq`), where the caller
    /// gives it (`set_query_bioseq`).
    query_bioseq: Option<u32>,
    /// The aligned subjects that are that Bioseq (`Hsps::add_query_subject`), of which one gives the
    /// masks of its rows (`Sequences::masks`).
    query_subjects: Vec<u32>,
}

impl<'a> OfQuery<'a> {
    pub(crate) fn new(sequences: &'a dyn ReportSequences, q_idx: usize) -> Self {
        Self {
            sequences,
            q_idx,
            found: FoundMolecules {
                other_rows: sequences.other_query_rows(q_idx),
                unreadable: None,
                subjects: sequences.subject_proteins(q_idx),
            },
            query_bioseq: None,
            query_subjects: Vec::new(),
        }
    }

    /// Gives the subject that is the query's own Bioseq in the section `hsps`
    /// (`Hsps::set_query_bioseq`), whose letters the query's rows read past the query's
    /// (`letters`).
    pub(crate) fn set_query_bioseq(&mut self, hsps: &Hsps) {
        self.query_bioseq = hsps.query_bioseq;
        self.query_subjects.clone_from(&hsps.query_subjects);
    }

    /// Whether the rows of subject `s_idx` are the one row of the subjects that are the query's own
    /// Bioseq, whose Seq-id is the query's (`Sequences::masks`).
    fn has_query_id(&self, s_idx: u32) -> bool {
        self.query_bioseq == Some(s_idx) && !self.query_subjects.is_empty()
    }

    /// The molecules of the Bioseqs that NCBI's scope finds for the query rows and the subjects,
    /// where the report's sequences tell (`ReportSequences::other_query_rows`,
    /// `subject_proteins`).
    pub(crate) fn molecules(&self) -> FoundMolecules<'a> {
        self.found
    }

    /// The query's letters where the subject `own` is the query's own Bioseq: that subject's past
    /// the query's (`letters`). Apart from `letters`, which every query row of every section calls
    /// and which has nothing to compare in a section without such a subject.
    #[cold]
    fn own_query_letters(&self, own: u32, from: u64, to: u64, out: &mut Vec<u8>) {
        let first = out.len();
        self.sequences.query_letters(self.q_idx, from, to, out);
        if ((out.len() - first) as u64) < (to + 1).saturating_sub(from) {
            out.truncate(first);
            self.sequences
                .subject_letters(self.q_idx, own, from, to, out);
        }
    }
}

impl Sequences for OfQuery<'_> {
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:226-258
    /// The letters of `seq`. A query that repeats the Seq-id of an earlier, longer record has that
    /// record's Bioseq (`query_batch::RepeatQuery`), of which the query's record holds its own
    /// interval alone: where the merge puts positions of the subject that is the same Bioseq
    /// (`query_bioseq`) in the query's row, those past the interval are read from that Bioseq. No
    /// section measured against NCBI reads them so (PR #2070, review rv2070r): where the subject's
    /// positions differ from the query's, NCBI's merge throws or gives them rows of their own.
    fn letters(&self, seq: SeqKey, from: u64, to: u64, out: &mut Vec<u8>) {
        match seq {
            SeqKey::Query => match self.query_bioseq {
                None => self.sequences.query_letters(self.q_idx, from, to, out),
                Some(own) => self.own_query_letters(own, from, to, out),
            },
            SeqKey::Subject(s_idx) => self
                .sequences
                .subject_letters(self.q_idx, s_idx, from, to, out),
            SeqKey::Row(row) => self.sequences.row_letters(row, from, to, out),
        }
    }

    fn size(&self, seq: SeqKey) -> Option<u64> {
        match seq {
            SeqKey::Query => self.sequences.query_size(self.q_idx),
            SeqKey::Row(_) => None,
            SeqKey::Subject(s_idx) => self.sequences.subject_size(self.q_idx, s_idx),
        }
    }

    /// A subject's Bioseq as NCBI's scope finds it (`ReportSequences::subject_proteins`), and the
    /// query's where it is a protein of the other molecule than the section's rows
    /// (`ReportSequences::other_query_rows`: blast_formatter's BLASTX or TBLASTX query whose Bioseq
    /// is a protein, its minus rows reversed); a query row's of another Bioseq (`SeqKey::Row`), the
    /// query's otherwise and the program's subjects' rows keep the reading they have without it
    /// (`false`: read only on minus rows, which a protein row of the program has none of).
    fn is_protein(&self, seq: SeqKey) -> bool {
        match seq {
            SeqKey::Query => self.found.other_rows.contains(&(SeqKey::Query, true)),
            SeqKey::Row(_) => false,
            SeqKey::Subject(s_idx) => self
                .found
                .subjects
                .and_then(|found| found.get(s_idx as usize).copied())
                .unwrap_or(false),
        }
    }

    fn label(&self, seq: SeqKey, out: &mut Vec<u8>) {
        match seq {
            SeqKey::Query => self.sequences.query_label(self.q_idx, out),
            SeqKey::Subject(s_idx) => self.sequences.subject_label(self.q_idx, s_idx, out),
            SeqKey::Row(row) => self.sequences.row_label(row, out),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1248-1251
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1047-1053
    /// A subject's rows take the masks of its Seq-id. The subjects that are the query's own Bioseq
    /// are one sequence, whose Seq-id is that of its first Dense-seg row, the query's
    /// (`CAlnMixSeq::m_SeqId`): its rows take the masks of the subject whose Seq-align id is that
    /// id (`seqid::relation::mask_id_is`), and none where each of them has another.
    fn masks(&self, seq: SeqKey, out: &mut Vec<Mask>) {
        match seq {
            SeqKey::Query => self.sequences.query_masks(self.q_idx, out),
            SeqKey::Subject(s_idx) if self.has_query_id(s_idx) => {
                let query = self.sequences.query_seq_id(self.q_idx);
                let named = (self.query_subjects.iter()).find(|&&subject| {
                    crate::seqid::relation::mask_id_is(
                        query,
                        self.sequences.subject_seq_id(subject),
                    )
                });
                if let Some(&subject) = named {
                    self.sequences.subject_masks(self.q_idx, subject, out);
                }
            }
            SeqKey::Subject(s_idx) => self.sequences.subject_masks(self.q_idx, s_idx, out),
            SeqKey::Row(row) => self.sequences.row_masks(self.q_idx, row, out),
        }
    }

    fn genetic_code(&self, master: bool) -> Option<crate::algorithm::tblastx::report::DisplayCode> {
        if master {
            self.sequences.query_genetic_code()
        } else {
            self.sequences.subject_genetic_code()
        }
    }

    fn rows_match(&self, a: SeqKey, b: SeqKey) -> bool {
        let id = |seq: SeqKey| match seq {
            SeqKey::Query => self.sequences.query_seq_id(self.q_idx),
            SeqKey::Subject(s_idx) if self.has_query_id(s_idx) => {
                self.sequences.query_seq_id(self.q_idx)
            }
            SeqKey::Subject(s_idx) => self.sequences.subject_seq_id(s_idx),
            SeqKey::Row(row) => self.sequences.row_seq_id(row),
        };
        a == b
            || (self.sequences.rows_match_by_id()
                && crate::seqid::relation::row_matches(id(a), id(b)))
    }

    fn group_end(&self, group: usize) -> Option<GroupEnd> {
        self.sequences.group_end(self.q_idx, group)
    }
}

/// The Seq-align id of a reported database sequence: its parsed Seq-align id (`parsed`,
/// `ParsedSubject::alignment_id`), else `gnl|BL_ORD_ID|n` of its OID `oid`
/// (`ReportSequences::subject_seq_id`, as `database_label` labels it).
pub(crate) fn database_seq_id(
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    oid: crate::seqdb::Oid,
) -> crate::report::seqid::SeqId<'_> {
    match parsed {
        Some(parsed) => crate::report::seqid::SeqId::Db(parsed.alignment_id()),
        None => crate::report::seqid::SeqId::BlOrdId(oid),
    }
}

/// The label of the rows of a Bioseq whose Seq-ids are `ids` (`x_FillSeqid` without
/// `eShowBlastStyleId`): with `-show_gis` (`eShowGi`) its GI when it has one, else the content of
/// its `WorstRank` best id with its version. A Bioseq of a local id `Query_N` or `Subject_N` (no
/// `-parse_deflines`) shows that string, one of a database without parsed Seq-ids
/// (`gnl|BL_ORD_ID|n`) its ordinal id `n` (the tag of a `general` id): the callers write those.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4545-4572
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:914-930
/// (`CSeq_id::eContent` is 1, passed as `with_version` true; `seqid::label::format_label`.)
pub(crate) fn fill_seqid(ids: &[crate::seqid::ParsedSeqId], show_gis: bool, out: &mut Vec<u8>) {
    if show_gis {
        let gi = crate::seqid::label::first_gi(ids);
        if gi > 0 {
            out.extend_from_slice(gi.to_string().as_bytes());
            return;
        }
    }
    if let Some(best) = crate::seqid::rank::find_best(ids, crate::seqid::rank::text_score) {
        crate::seqid::label::format_label(best, true, out);
    }
}

/// Appends the letters `from..=to` (positions in the records) of a query whose letters are
/// `letters` (a record's in upper case, a PSSM query's Bioseq letters as they are:
/// `row_letters::QueryLetters::get`) and start at the record position `shift` (the searched
/// letters of TBLASTN and TBLASTX: the `-query_loc` interval's start, `Placements::offset`;
/// BLASTN's whole record: 0, `algorithm::blastn::pairwise::QueryRecords`): the letters that the
/// sections of the reports read (`ReportSequences::query_letters`), as far as the letters go.
pub(crate) fn query_record_letters(
    letters: crate::report::row_letters::QueryLetters<'_>,
    shift: usize,
    from: u64,
    to: u64,
    out: &mut Vec<u8>,
) {
    for position in from as usize - shift..=to as usize - shift {
        let Some(letter) = letters.get(position) else {
            break;
        };
        out.push(letter);
    }
}

/// The label of the rows of a FASTA record read as a query or a `-subject` subject: its Seq-ids
/// with `-parse_deflines` (`fill_seqid`), else its local id (`Query_N`, `Subject_N`).
pub(crate) fn record_label(
    record: &crate::blastinput::fasta_reader::FastaRecord,
    show_gis: bool,
    out: &mut Vec<u8>,
) {
    seq_id_label(record.believed(), record.seq_id(), show_gis, out);
}

/// `record_label` of a record whose `-parse_deflines` Seq-ids are `believed` (`None` without the
/// option) and whose Seq-id is `seq_id` (BLASTX's records, which have their own type).
pub(crate) fn seq_id_label(
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    seq_id: crate::report::seqid::SeqId<'_>,
    show_gis: bool,
    out: &mut Vec<u8>,
) {
    match believed {
        Some(ids) => fill_seqid(&ids.ids, show_gis, out),
        None => seq_id.sam_name(out),
    }
}

/// The label of the rows of a database sequence: its parsed Seq-ids
/// (`ParsedSubject::anchored_label`), else `gnl|BL_ORD_ID|<oid>`, whose label is the tag
/// (`GetLabel` of a `general` id, `fill_seqid`): its OID in the opened database, not its ordinal id
/// where a list or an alias range leaves sequences out (`seqdb::Oid`, as
/// `report::record::SubjectNames::Database`; review 3 of line RG T3a, D2).
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2231-2236
pub(crate) fn database_label(
    parsed: Option<&crate::report::db_subject::ParsedSubject>,
    oid: crate::seqdb::Oid,
    out: &mut Vec<u8>,
) {
    match parsed {
        Some(parsed) => parsed.anchored_label(out),
        None => out.extend_from_slice(oid.get().to_string().as_bytes()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-262
/// Whether the `-subject` record `subject` is query `query`'s own Bioseq in the query's section,
/// whose rows `CAlnMix` tells apart by their Bioseq handles: where NCBI's scope finds a query's
/// Bioseq for the record (`found`: `FoundFrom::of_with_own` of the call's query and the record's
/// subject index, line RG-XT item X7-6; the callers without a find give `None`), whether that is
/// the query's own; else whether the query is one record with the subject (the same definition
/// line and letters, `BelievedIds::shared`) and the subject has its id.
pub(crate) fn subject_is_query_record(
    query: &crate::blastinput::fasta_reader::FastaRecord,
    subject: &crate::blastinput::fasta_reader::FastaRecord,
    found: Option<(&crate::report::shown_bioseq::FoundBioseq, bool)>,
) -> bool {
    if let Some((_, own)) = found {
        return own;
    }
    match (query.believed(), subject.believed()) {
        (Some(query), Some(subject)) => query.shared.is_some() && subject.best == query.best,
        _ => false,
    }
}

/// Whether the reports ask if NCBI BLAST+ aborts on a query-anchored section of the `-subject`
/// search's query `query` ([`aborted_section`]; `pairwise::section_aborts` decides): where the
/// query is one record with a subject (`BelievedIds::shared`), or where NCBI's scope finds the
/// query's own Bioseq for a subject that the query reports (`reports_own`, of
/// [`subject_is_query_record`] with `FoundFrom::of_with_own`, line RG-XT item X7-6), asked only
/// where the scope finds a query for some record (`finds`, as a database search's
/// `finds_queries`; false for the callers without a find).
pub(crate) fn subject_section_asked(
    query: &crate::blastinput::fasta_reader::FastaRecord,
    finds: bool,
    reports_own: impl FnOnce() -> bool,
) -> bool {
    query.believed().is_some_and(|ids| ids.shared.is_some()) || (finds && reports_own())
}

/// The refusal of a run whose query, of the ids `believed` (one record as a query and as a subject
/// under `-parse_deflines`, or a query whose own Bioseq NCBI's scope finds for a reported sequence
/// or `-subject` record: `subject_section_asked`), has a query-anchored section that NCBI BLAST+
/// aborts on (`merge_stop`, asked by `pairwise::section_aborts` and
/// `pairwise::anchored_section_stop`), named by its Seq-align id (`label::fasta`; the callers pass
/// `FastaRecord::seq_loc_believed`). It is LOSAT's refusal (`common::database::parsed_records_refusal`), not an
/// error of the engine, in every program (exit status 1).
pub(crate) fn aborted_section(
    believed: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
    program: &str,
) -> anyhow::Error {
    let mut fasta = Vec::new();
    if let Some(ids) = believed {
        crate::seqid::label::fasta(&ids.best, &mut fasta);
    }
    crate::algorithm::common::database::parsed_records_refusal(format!(
        "the record {} is both a query and a subject under -parse_deflines and NCBI BLAST+ aborts \
         on its query-anchored alignments (outfmt 1 to 4), whose merge leaves out the subject's \
         rows; this is not supported by LOSAT's {program}",
        String::from_utf8_lossy(&fasta)
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:617-658
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1694-1770
/// Formats 1 to 4: `eShowIdentity` (`.` for a letter equal to the query's: 1 and 3) and
/// `eMasterAnchored` (only the query's columns, with the rows' insertions below them: 1 and 2);
/// `html`, `eHtml` (`-html`): the rows' masks in NCBI's spans (`output_seq`). Of the HTML of
/// NCBI's query-anchored rows, only the spans reach the bytes: the rows' id links and anchors need
/// `eHyperLinkMasterSeqid`, `eHyperLinkSlaveSeqid`, `eShowCheckBox` or `eSequenceRetrieval`, and
/// the colours `eColorDifferentBases`, none of which a BLAST program sets (`s_SetFlags`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct View {
    pub(crate) identity: bool,
    pub(crate) anchored: bool,
    pub(crate) html: bool,
}

/// An error that NCBI's code reaches only with input that a BLAST search does not make.
fn internal(what: &str) -> io::Error {
    io::Error::other(format!(
        "LOSAT internal error in the query-anchored report: {what}"
    ))
}

/// The merged Dense-seg of each frame group of `hsps` with HSPs and a merge, in the groups' order
/// (`aln_mix::merge`; a group whose `Add`s all threw has none), and `numDistinctFrames`, the count
/// of the groups with HSPs (also one whose HSPs all threw: none can, a sequence's first match never
/// meets another strand). NCBI merges every group before the section's first byte; the first error
/// ends it.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2054-2093
fn merge_groups(hsps: &Hsps) -> Result<(Vec<(usize, Denseg)>, usize), aln_mix::MixError> {
    let groups = hsps.groups();
    let mut merged = Vec::new();
    for (group, indices) in groups.iter().enumerate() {
        if indices.is_empty() {
            continue;
        }
        if let Some(denseg) = aln_mix::merge(hsps, indices)? {
            merged.push((group, denseg));
        }
    }
    let num_distinct_frames = groups.iter().filter(|indices| !indices.is_empty()).count();
    Ok((merged, num_distinct_frames))
}

/// The error of the merge of `hsps` (`write_decorated_section`, `write_unreadable_section`):
/// LOSAT's refusal (`UnreadableMergeRefusal`) where a query row of the molecule `other` with
/// protein letters (`Hsps::set_query_unreadable`, `Hsps::set_unreadable_program`), a query row of
/// the other molecule than the subjects' or the section's rows' (`Hsps::set_other_query_row`), a
/// subject's Bioseq of the other molecule than its rows' (`Hsps::found_other_subject`), or the
/// query's own Bioseq as a subject (`Hsps::has_own_bioseq`) makes NCBI's merge fail without a
/// checkable result (`MergeFailure`), else `unasked_merge_stop` (NCBI's exception,
/// `MixError::NcbiThrows`, among them).
fn merge_error(hsps: &Hsps, error: aln_mix::MixError) -> io::Error {
    let of = match (&hsps.unreadable_program, hsps.other_queries.first()) {
        (Some(program), _) => Some(MergeOf::PssmOther(program.to_string())),
        (None, Some(&(_, protein))) => Some(MergeOf::QueryRow { protein }),
        (None, None) => hsps
            .found_other_subject()
            .map(|protein| MergeOf::FoundSubject { protein })
            .or_else(|| hsps.has_own_bioseq().then_some(MergeOf::OwnBioseq)),
    };
    match (MergeFailure::of(&error), of) {
        (Some(failure), Some(of)) => UnreadableMergeRefusal { of, failure }.error(),
        _ => unasked_merge_stop(error),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1206-1208
/// The map of the merged group `denseg` that the section's display reads: anchored on the
/// query's row (`AlnMap::set_anchor`) in the anchored views (`anchored`, `View::anchored`:
/// outfmt 1 and 2, `eMasterAnchored`). One owner for the writer (`write_decorated_section`) and
/// the check of where each group's display ends (`group_ends`).
fn group_map<'d>(
    denseg: &'d Denseg,
    buffers: &'d mut aln_vec::MapBuffers,
    anchored: bool,
) -> Result<AlnMap<'d>, &'static str> {
    let mut map = AlnMap::new_in(denseg, buffers)?;
    if anchored {
        map.set_anchor(0)?;
    }
    Ok(map)
}

/// Where the display of one alignment (one `CAlnVec`: outfmt 0's HSP, a merged group of a
/// query-anchored section) ends at a read of its rows' letters that throws, which the
/// display's `catch` takes (showalign.cpp:1975-1979 per HSP, :2093-2110 per group); `None` (in
/// an `Option`): no read throws.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum GroupEnd {
    /// A read of `x_PrepareRowData` (`GetWholeAlnSeqString` of each row), before the display
    /// writes anything of the alignment: outfmt 0 writes its skip line, a group its heading
    /// alone. Holds the row: under `-html` outfmt 0 has read what the rows before it and its
    /// own definition lines give (blast_formatter's `DisplaySkips::before_subject`).
    Prepare(usize),
    /// A read of an insertion on the line (block) of this index (`x_DoFills` of
    /// `x_DisplayRowDataSet`, the anchored views'), which NCBI builds in a string of its own
    /// before it writes it (showalign.cpp:1459-1468): the group's heading and its lines before
    /// that one (`Block(0)`: the heading alone, as `Prepare`).
    Block(usize),
}

/// One read of a row's letters that the display makes (`GetSeqString` of `row` from `from` to
/// `to`, the row's positions as `AlnMap::seq_string` takes them), in `display_reads`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DisplayRead {
    /// A read of `GetWholeAlnSeqString` (`AlnMap::seq_string_reads`).
    Prepare { row: usize, from: u64, to: u64 },
    /// A read of an insertion (`x_DoFills`), whose letters' number places the next one.
    Insert { row: usize, from: u64, to: u64 },
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1809-1815
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1278-1283
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1452-1469
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1528-1532
/// The reads of the rows' letters that the display of the alignment of `map` makes, in its
/// order, each given to `read` (the letters' number, or `None` where the read throws), and where
/// the first that throws ends the display (`GroupEnd`; `None`: none throws). First
/// `x_PrepareRowData`'s: `GetWholeAlnSeqString` of row 0, then of each next row
/// (`AlnMap::seq_string_reads`; none of an insertion where `map` has an anchor). Then, with the
/// anchored views' line length (`line_length`; `None` for the other views, whose display reads
/// nothing more), the insertions' reads of each line (`x_DisplayRowData`'s blocks, as
/// `display_rows` walks them): of each row with letters on the line (`has_sequence`) in order,
/// its insertions on the line (`line_inserts`, of `AlnMap::row_inserts`: as
/// `whole_aln_seq_string` records them, no letter read) in `x_DoFills`' order (`fill_rounds`).
/// One owner of what the display reads, for blast_formatter's check of an alignment whose
/// Bioseq does not read whole (`LetterCache::display_end`), whose model of NCBI's sequence
/// vectors keeps one vector per row across all these reads, as the `CAlnVec` does.
pub(crate) fn display_reads<E: From<io::Error>>(
    map: &AlnMap<'_>,
    line_length: Option<usize>,
    mut read: impl FnMut(DisplayRead) -> Result<Option<usize>, E>,
) -> Result<Option<GroupEnd>, E> {
    let num_rows = map.num_rows();
    for row in 0..num_rows {
        // `Err(None)`: the read throws.
        let prepared = map.seq_string_reads(row, |from, to| {
            match read(DisplayRead::Prepare { row, from, to }) {
                Ok(Some(_)) => Ok(()),
                Ok(None) => Err(None),
                Err(error) => Err(Some(error)),
            }
        });
        match prepared {
            Ok(()) => {}
            Err(None) => return Ok(Some(GroupEnd::Prepare(row))),
            Err(Some(error)) => return Err(error),
        }
    }
    let Some(line_length) = line_length else {
        return Ok(None);
    };
    let mut wide = aln_vec::WideRows::default();
    let mut strings = Vec::with_capacity(num_rows);
    let mut row_rng = Vec::with_capacity(num_rows);
    for row in 0..num_rows {
        row_rng.push(map.seq_aln_range(row));
        strings.push(map.row_inserts(row, &mut wide)?);
    }
    let aln_stop = i64::from(map.aln_stop() as i32);
    // The bar and letter lines of a row's insertions, which only place the next ones here.
    let mut lines = Vec::new();
    let (mut j, mut block) = (0i64, 0usize);
    while j <= aln_stop {
        let (actual_line_len, cur_range) = line_range(map, j, line_length);
        for (row, string) in strings.iter_mut().enumerate() {
            if !has_sequence(cur_range, row_rng[row]) {
                continue;
            }
            let insert_list = line_inserts(string, row, j + line_length as i64, &mut wide);
            lines.clear();
            let read_all = fill_rounds(
                actual_line_len,
                j,
                insert_list,
                &mut lines,
                |insert, new_insert| -> Result<bool, E> {
                    let (from, to) = insert.seq_range();
                    Ok(match read(DisplayRead::Insert { row, from, to })? {
                        Some(letters) => {
                            new_insert.resize(new_insert.len() + letters, b' ');
                            true
                        }
                        None => false,
                    })
                },
            )?;
            if !read_all {
                return Ok(Some(GroupEnd::Block(block)));
            }
        }
        j += line_length as i64;
        block += 1;
    }
    Ok(None)
}

/// The merged groups of the section of `hsps` (`merge_groups`; each by its index in
/// `K_FRAME_CONVERSION`, in the merge's order) whose display ends at a read of its rows' letters
/// that throws, with where (`GroupEnd`), `group_end` asking it of each group's map
/// (blast_formatter's `LetterCache::display_end`, before the object's first byte). The map is
/// the writer's (`group_map`): anchored on the query's row in the anchored views (`anchored`,
/// outfmt 1 and 2, `write_decorated_section`), whose display reads the insertions block by
/// block. None where the merge stops: the writer meets the same merge, whose stops are asked
/// as `merge_stop`'s.
pub(crate) fn group_ends<E>(
    hsps: &Hsps,
    anchored: bool,
    mut group_end: impl FnMut(&AlnMap<'_>) -> Result<Option<GroupEnd>, E>,
) -> Result<Vec<(usize, GroupEnd)>, E> {
    let mut ends = Vec::new();
    if hsps.is_empty() {
        return Ok(ends);
    }
    let Ok((merged, _)) = merge_groups(hsps) else {
        return Ok(ends);
    };
    let mut buffers = aln_vec::MapBuffers::default();
    for (group, denseg) in &merged {
        let Ok(map) = group_map(denseg, &mut buffers, anchored) else {
            continue;
        };
        if let Some(end) = group_end(&map)? {
            ends.push((*group, end));
        }
    }
    Ok(ends)
}

/// The refusal of a section with a query row of the other molecule than the subjects' or the
/// section's rows' (`Hsps::set_other_query_row`), whose merge NCBI cannot finish (`merge_error`),
/// asked before the object's first byte as the aborts of `merge_stop` are (blast_formatter's
/// `validate_object_hits`): NCBI's output before its crash is what its stream had flushed, which
/// depends on its buffer, so no prefix of it is NCBI's. `Ok` for a section without such a row and
/// for a merge that ends otherwise (the writer meets the same merge: NCBI's exception is written
/// after the report's bytes before the section, as NCBI writes it).
pub(crate) fn refuse_other_row_merge(hsps: &Hsps) -> io::Result<()> {
    if hsps.other_queries.is_empty() {
        return Ok(());
    }
    match merge_groups(hsps) {
        Err(error) if MergeFailure::of(&error).is_some() => Err(merge_error(hsps, error)),
        _ => Ok(()),
    }
}

/// The error of a merge that `merge_error` names no refusal for: NCBI's exception, a stop that the
/// program's report asked before the query's first byte, or a failure (`MergeFailure`) of a section
/// whose rows are all of one molecule and that has no Bioseq on both rows, whose merge has none.
fn unasked_merge_stop(error: aln_mix::MixError) -> io::Error {
    match error {
        aln_mix::MixError::Internal(what) => internal(what),
        // `merge_stop`, which the program's report asks before the query's first byte.
        aln_mix::MixError::NcbiAborts => internal("a section that NCBI BLAST+ aborts on"),
        // `section_frees`, asked as `merge_stop` is.
        aln_mix::MixError::NcbiFreesSegment => {
            internal("a section whose merge NCBI BLAST+ frees a segment in")
        }
        // From here to `NcbiStepsOffStarts`, `merge_error` refuses each in a section with a row of
        // the other molecule or with the query's own Bioseq (`MergeOf`), so these arms are reached
        // only by the others, whose every row is of its Dense-seg's molecule and holds the starts
        // of one frame.
        aln_mix::MixError::NcbiNullSecondRow => {
            internal("a section whose merge NCBI BLAST+ writes through a null row in")
        }
        aln_mix::MixError::NcbiReadsPastEnd => internal("a row's segments ended early"),
        aln_mix::MixError::NcbiWrapsLength => {
            internal("a section whose merge NCBI BLAST+ takes a length below zero in")
        }
        aln_mix::MixError::NcbiRunsWithoutEnd => {
            internal("a section whose merge NCBI BLAST+ does not end in")
        }
        aln_mix::MixError::NcbiStepsOffStarts => {
            internal("a section whose merge NCBI BLAST+ reads or steps outside a row's starts in")
        }
        aln_mix::MixError::NcbiThrows(exception) => exception.into_io_error(),
    }
}

/// Writes the section of one query whose HSPs are `hsps`. The caller writes none for an empty
/// Seq-align set (`-num_alignments 0`: `DisplaySeqalign` returns before its first byte); a set
/// whose every aligned subject has no Bioseq (`pairwise::section_hsps` leaves them out of the
/// merge) gives no HSP here: the line feed alone, as each frame's empty mix throws in the loop's
/// `try`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1911-1918
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2055-2111
/// Each group's HSPs are added in order (`aln_mix::merge`; an HSP whose `Add` throws is left
/// out) and merged (`merge_groups`). A group without a merged Dense-seg is skipped (`GetDenseg`
/// throws). A merge that throws (`Merge` is outside the `try`: TBLASTX's query record that is
/// also a subject, `aln_mix::MixError::NcbiThrows`) fails the section with NCBI's exception before
/// its first byte, as NCBI's leaves `DisplaySeqalign` there (`NcbiException::into_io_error`; the
/// program's report ends with it, `cli::NativeError::of_writer`).
#[inline(always)]
pub(crate) fn write_section<W: Write + ?Sized>(
    writer: &mut W,
    view: View,
    line_length: usize,
    hsps: &Hsps,
    sequences: &dyn Sequences,
) -> io::Result<()> {
    write_decorated_section(
        writer,
        view,
        line_length,
        hsps,
        sequences,
        &super::pairwise::PlainRows,
    )
}

/// `write_section` with the query feature of `decoration` (PHI-BLAST's `pattern` row,
/// `phi_round::PatternRow`) over the query's row of each line that it meets
/// (`display_row_data_set`); `pairwise::PlainRows` has none.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2142-2162
pub(crate) fn write_decorated_section<W: Write + ?Sized, D: super::pairwise::RowDecoration>(
    writer: &mut W,
    view: View,
    line_length: usize,
    hsps: &Hsps,
    sequences: &dyn Sequences,
    decoration: &D,
) -> io::Result<()> {
    if hsps.is_empty() {
        return writer.write_all(b"\n");
    }
    // A merge of a query row of the other molecule than the subjects' or the section's rows'
    // (`Hsps::set_other_query_row`) can fail as that of a PSSM query of the molecule `other` does
    // (`write_unreadable_section`): LOSAT refuses where NCBI's merge has no checkable result,
    // which blast_formatter asks before the object's first byte (`refuse_other_row_merge`).
    let (merged, num_distinct_frames) =
        merge_groups(hsps).map_err(|error| merge_error(hsps, error))?;
    writer.write_all(b"\n")?;
    let mut buffers = aln_vec::MapBuffers::default();
    for (group, denseg) in &merged {
        let map = group_map(denseg, &mut buffers, view.anchored).map_err(internal)?;
        if num_distinct_frames > 1 {
            writer.write_all(b"For reading frame ")?;
            writer.write_all(K_FRAME_CONVERSION[*group].as_bytes())?;
            writer.write_all(b" of query sequence:\n\n")?;
        }
        // A group whose display throws at a read of its rows' letters (`Sequences::group_end`)
        // in `x_PrepareRowData`'s first step writes its heading alone (the line above where the
        // section has more than one group, else nothing); at an insertion's read of a line, its
        // lines before that one (`display_rows`).
        let end = sequences.group_end(*group);
        if matches!(end, Some(GroupEnd::Prepare(_))) {
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2092-2109
        // (cited at this function)
        // A row that `x_PrepareRowData` cannot translate (`aln_vec::UnknownGeneticCode`) throws
        // inside the `try` of the group, after its heading and before any line of it: NCBI
        // writes nothing more of the group. The query's row of width 3 in the merged map takes
        // the frame of its positions (`prepare_rows`).
        let rows = match prepare_rows(&map, line_length, hsps.query_length, sequences, decoration) {
            Err(error)
                if aln_vec::UnknownGeneticCode::is(&error)
                    || aln_vec::TranslateNaToAa::is(&error) =>
            {
                continue
            }
            rows => rows?,
        };
        display_rows(
            writer,
            &map,
            (view, line_length),
            rows,
            sequences,
            decoration,
            end,
        )?;
    }
    Ok(())
}

/// Writes a search's section of one query whose letters NCBI's display cannot read (`pairwise::
/// UnreadableQuery`, a PSSM query of the molecule `other`), whose HSPs are `hsps` with the query
/// marked so in the report's program (`Hsps::set_query_unreadable`: its Bioseq not a protein, the
/// program's name in LOSAT's words, as `PSIBLAST`; blast_formatter's sections of such a query are
/// `write_section`'s, whose groups end at the same read, `GroupEnd::Prepare`). The caller writes
/// none for an empty Seq-align set (`-num_alignments 0`); an empty `hsps` here means every aligned
/// subject had no Bioseq (`pairwise::blastp_section_hsps` / `section_hsps` left them out), for
/// which NCBI writes the line feed alone (`showalign.cpp:2000-2095`), as `write_section` does.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2054-2112 (cited at
/// `merge_groups` and `write_section`)
/// NCBI adds and merges the HSPs as `write_section` does: no `Add` throws (each Seq-id resolves,
/// and the width check of `CAlnMixSequences::Add` is in debug builds only), so each group with
/// HSPs is merged, its rows with the widths `x_Merge` gives a query that is not a protein
/// (`aln_mix::Mix::merge`). Where every merge returns, NCBI writes the line feed, then each merged
/// group's heading `For reading frame` (where more than one group has HSPs) and its display,
/// whose `x_PrepareRowData` reads the query's letters as the alignment's first step and throws
/// (`pairwise::UnreadableQuery`), caught by the group's `try`: the section is that line feed.
/// Where a merge fails (`Merge` is outside the `try`), NCBI's run ends there, before the section's
/// first byte:
/// - With the merge's own `CAlnException` (`aln_mix::MixError::NcbiThrows`, exit status 255),
///   which is deterministic from the HSP coordinates (`X_MERGE_START_ITERATOR`,
///   `X_MERGE_PROPER_ROW`, `BUILD_INFINITE_LOOP`). LOSAT reproduces it through
///   `NcbiException::into_io_error` as `write_section` does (`cli::NativeError::of_writer`), after
///   the bytes of the report before the section.
/// - With `CObjectException` where `Build` reads past the end of a row's starts
///   (`aln_mix::MixError::NcbiReadsPastEnd`, exit status 255, undefined behavior), with SIGSEGV
///   where it writes through a null row (`aln_mix::MixError::NcbiNullSecondRow`; its output then
///   stops where its stream last flushed), with a read of freed memory where
///   `FillUnalignedRegions` replaces the last reference to a segment that `x_CreateDenseg` then
///   reads (`aln_mix::MixError::NcbiFreesSegment`: the rows of the widths 3 and 1 can leave a
///   fill's start on a start of the row, and the merge's cut of a segment after 0 letters frees
///   it in the same way), with a segment length below zero where a match's walk finds the next
///   start before its own position (`aln_mix::MixError::NcbiWrapsLength`: NCBI then runs forever
///   or goes on with lengths near 2^32), without end where a match's walk makes segments of 0
///   letters and stays where it is (`aln_mix::MixError::NcbiRunsWithoutEnd`), or with a read or
///   step of a segment's start iterator that is a row's `end()`, a step back before a row's first
///   start, or a read of a row's `end()` where the walk of a match's second row passes the first
///   row's last start because a cut written through a segment's start iterator that names another
///   of its starts on that row left the match's segments there shorter than the match
///   (`aln_mix::MixError::NcbiStepsOffStarts`). Each of those six
///   is an NCBI failure without a checkable valid result (AGENTS.md rule 3): undefined behavior
///   (the read past the end, the free, the iterator outside the starts), a crash, a length that
///   wraps, or no end. So LOSAT refuses there (`UnreadableMergeRefusal`): the search programs after
///   the bytes of the report before the section, which NCBI writes before its failure;
///   blast_formatter before the object's first byte, as it asks the merge of the same section there
///   (`refuse_other_row_merge`). A start iterator at a row's
///   `end()` that NCBI only stores and compares is no failure: the merge goes on with it to the
///   section's own end (see `aln_mix::MixError::NcbiStepsOffStarts`).
///
/// The merge reads the HSPs' positions and lengths only (no
/// `fCalcScore`), so the encoding of the PSSM's sequence plays no part. A PSSM query is never one
/// of the subjects' Bioseqs (only a FASTA query record is, `subject_is_query_record`), so
/// `MixError::NcbiAborts` stays an internal error.
pub(crate) fn write_unreadable_section<W: Write + ?Sized>(
    writer: &mut W,
    hsps: &Hsps,
) -> io::Result<()> {
    if hsps.is_empty() {
        return writer.write_all(b"\n");
    }
    let (merged, num_distinct_frames) =
        merge_groups(hsps).map_err(|error| merge_error(hsps, error))?;
    writer.write_all(b"\n")?;
    if num_distinct_frames > 1 {
        for (group, _) in &merged {
            writer.write_all(b"For reading frame ")?;
            writer.write_all(K_FRAME_CONVERSION[*group].as_bytes())?;
            writer.write_all(b" of query sequence:\n\n")?;
        }
    }
    Ok(())
}

/// How NCBI BLAST+ 2.17.0 ends where its merge of the HSPs of a query that its display cannot
/// read hits undefined behavior, crashes, wraps a segment length, runs without end, or reads or
/// steps outside a row's starts (`write_unreadable_section`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum MergeFailure {
    /// `CObjectException` where `Build` reads past the end of a row's starts
    /// (`aln_mix::MixError::NcbiReadsPastEnd`, undefined behavior; exit status 255).
    ReadsPastEnd,
    /// SIGSEGV (`aln_mix::MixError::NcbiNullSecondRow`).
    Crash,
    /// A read of memory that NCBI has freed (`aln_mix::MixError::NcbiFreesSegment`), whose result
    /// is undefined.
    Freed,
    /// A segment length below zero (`aln_mix::MixError::NcbiWrapsLength`), after which NCBI runs
    /// forever or goes on with lengths near 2^32.
    Wraps,
    /// A walk that makes segments of 0 letters and does not move
    /// (`aln_mix::MixError::NcbiRunsWithoutEnd`): NCBI runs at the same memory without end.
    Endless,
    /// A read or step of a segment's start iterator that is a row's `end()`, a step back before a
    /// row's first start, or a read of a row's `end()` by a second row's walk that passes the
    /// first row's last start (`aln_mix::MixError::NcbiStepsOffStarts`): undefined behavior.
    OffStarts,
}

impl MergeFailure {
    /// The failure of the merge's `error`; `None` for an exception or an error of LOSAT's.
    fn of(error: &aln_mix::MixError) -> Option<Self> {
        match error {
            aln_mix::MixError::NcbiReadsPastEnd => Some(Self::ReadsPastEnd),
            aln_mix::MixError::NcbiNullSecondRow => Some(Self::Crash),
            aln_mix::MixError::NcbiFreesSegment => Some(Self::Freed),
            aln_mix::MixError::NcbiWrapsLength => Some(Self::Wraps),
            aln_mix::MixError::NcbiRunsWithoutEnd => Some(Self::Endless),
            aln_mix::MixError::NcbiStepsOffStarts => Some(Self::OffStarts),
            _ => None,
        }
    }
}

/// LOSAT's refusal of the query-anchored section (outfmt 1 to 4) of a query that NCBI's display
/// cannot read, where NCBI's merge of its HSPs fails without a checkable result
/// (`write_unreadable_section`): NCBI BLAST+ 2.17.0 stops there (`failure`). It travels as the
/// `io::Error` of the report's writes (`error`), which the programs pass on as LOSAT's error, not
/// as NCBI's exception or a failed write (`cli::NativeError::of_writer`,
/// `cli::ReportStream::finish`), so the run stops with this text and exit status 1.
#[derive(Debug)]
pub(crate) struct UnreadableMergeRefusal {
    /// Whose merge fails.
    of: MergeOf,
    /// How NCBI's run ends there.
    failure: MergeFailure,
}

/// The section whose merge NCBI cannot finish (`UnreadableMergeRefusal`).
#[derive(Debug)]
enum MergeOf {
    /// A query of the molecule `other` (psiblast's and tblastn's PSSM query, which the text
    /// names: no search of NCBI BLAST+'s writes another) in the report of the program run, in
    /// LOSAT's words (`PSIBLAST`, `BLAST_FORMATTER`; `Hsps::unreadable_program`).
    PssmOther(String),
    /// An archive's query row of the other molecule than the subjects' or the section's rows', a
    /// protein if `protein` (`Hsps::set_other_query_row`, `write_section`).
    QueryRow { protein: bool },
    /// A Bioseq that NCBI's scope finds in the place of a subject, of the other molecule than the
    /// program's subjects, a protein if `protein` (`Hsps::found_other_subject`: TBLASTN's protein
    /// query, BLASTX's or RPSTBLASTN's nucleotide query; blast_formatter's database or query
    /// Bioseq).
    FoundSubject { protein: bool },
    /// The query's own Bioseq as a subject, of the molecule of its rows (`Hsps::has_own_bioseq`).
    /// NCBI's mix keeps both rows of such an HSP on one sequence, and TBLASTX's can put a segment
    /// there that reaches past the row's next start (`aln_mix` module doc).
    OwnBioseq,
}

impl UnreadableMergeRefusal {
    /// The refusal as the error of the report's writes.
    fn error(self) -> io::Error {
        io::Error::new(io::ErrorKind::Unsupported, self)
    }
}

impl std::fmt::Display for UnreadableMergeRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let end = match self.failure {
            MergeFailure::ReadsPastEnd => {
                "reads past the end of a row's starts and stops with a C++ exception"
            }
            MergeFailure::Crash => "crashes",
            MergeFailure::Freed => "reads memory that it has freed",
            MergeFailure::Wraps => "computes a segment length below zero",
            MergeFailure::Endless => "never ends",
            MergeFailure::OffStarts => "reads or steps outside a row's starts",
        };
        match &self.of {
            MergeOf::PssmOther(program) => write!(
                f,
                "-outfmt 1 to 4 with a PSSM query of the molecule other is not supported by \
                 LOSAT's {program} where NCBI BLAST+ 2.17.0 cannot merge the query's alignments \
                 (it reads such a query as a nucleotide sequence there, and {end})"
            ),
            MergeOf::QueryRow { protein } => {
                let (found, wanted) = if *protein {
                    ("protein", "nucleotide")
                } else {
                    ("nucleotide", "protein")
                };
                write!(
                    f,
                    "-outfmt 1 to 4 with a query id that names a {found} sequence where the \
                     program or the subjects call for a {wanted} sequence is not supported by \
                     LOSAT where NCBI BLAST+ 2.17.0 cannot merge the query's alignments (it reads \
                     the query's rows as {found} rows there, and {end})"
                )
            }
            MergeOf::FoundSubject { protein } => {
                let found = if *protein { "protein" } else { "nucleotide" };
                write!(
                    f,
                    "-outfmt 1 to 4 with a subject whose Seq-id names a {found} query or database \
                     sequence is not supported by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the \
                     query's alignments (it reads that subject's rows as {found} rows there, and \
                     {end})"
                )
            }
            MergeOf::OwnBioseq => write!(
                f,
                "-outfmt 1 to 4 with a query that is also a subject (one Seq-id) is not supported \
                 by LOSAT where NCBI BLAST+ 2.17.0 cannot merge the query's alignments (it puts \
                 the rows of both on one sequence there, and {end})"
            ),
        }
    }
}

impl std::error::Error for UnreadableMergeRefusal {}

/// How NCBI BLAST+'s merge of a query-anchored section stops before the section's first byte,
/// where the report ends (`merge_stop`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum MergeStop {
    /// `aln_mix::MixError::NcbiAborts`: the merge leaves out the rows of the query's own Bioseq
    /// while segments hold them.
    Aborts,
    /// `aln_mix::MixError::NcbiThrows`: the report ends with NCBI's exception (`write_section`).
    Throws,
}

/// Where NCBI BLAST+'s merge of the section of `hsps` stops, its groups merged in order (`None`:
/// a section that it writes). On an abort (`MergeStop::Aborts`) a program asks it before any
/// format of the search's call is written and refuses the run there
/// (`pairwise::blastp_section_aborts`; in a block search, after the reports of the blocks
/// before): NCBI's output before the abort is what its stream had flushed, which depends on its
/// buffer (to a file or a pipe, the version line and the two `NcbiEndl` of `PrintProlog`,
/// blast_format.cpp:387-395, plus each full buffer; more on a terminal), so no prefix of it is
/// NCBI's and LOSAT writes none of the call's. Only a section with the query's own Bioseq can get
/// there (an ordinary subject's row takes its first match, `x_SecondRowFits`), so the others are
/// not merged here, but for a section with a subject's Bioseq of the other molecule than its
/// Dense-seg rows (`Hsps::found_other_subject`), whose widths the merge mixes as for a PSSM query
/// of the molecule other (`aln_mix` module doc): where NCBI's merge of it fails without a
/// checkable result (`MergeFailure`), LOSAT's refusal (`merge_error`, the writer's text). A merge
/// that throws first (`MergeStop::Throws`: TBLASTX's, and BLASTX's with a database sequence whose
/// Seq-id names the query's record) is not an abort: the application catches NCBI's exception and
/// exits, its stream flushed, and `write_section` writes what NCBI writes before it and fails
/// with it.
pub(crate) fn merge_stop(hsps: &Hsps) -> io::Result<Option<MergeStop>> {
    let shared = hsps.has_own_bioseq();
    let found_other = hsps.found_other_subject().is_some();
    if !(shared || found_other) || hsps.is_empty() {
        return Ok(None);
    }
    for indices in hsps.groups().iter().filter(|indices| !indices.is_empty()) {
        match aln_mix::merge(hsps, indices) {
            Ok(_) => {}
            // A section with query rows of the other molecule than the subjects' or the section's
            // rows' (blast_formatter's `Hsps::set_other_query_row`; a search marks none), or with a
            // subject's Bioseq of the other molecule (`found_other`) and not the query's own: the
            // writer's refusal of its merge (`merge_error`), one text for this check and the
            // writer (also for its null row below). Where the merge of the same HSPs, every row of
            // the program's molecules, stops on the query's own Bioseq too, that Bioseq is the
            // cause, not the found molecule (blast_formatter row `6i_tna700oth_1`:
            // kb12h_tn_a700_db_1's query of the molecule `other`). The subjects' found molecules go
            // with the marks: in an untranslated section a subject of the other molecule marks the
            // query row too, and is the cause itself in the row `6i_v_sA_1`.
            Err(error)
                if (!hsps.other_queries.is_empty() || (found_other && !shared))
                    && MergeFailure::of(&error).is_some() =>
            {
                let of_program = Hsps {
                    other_queries: Vec::new(),
                    subject_proteins: Vec::new(),
                    ..hsps.clone()
                };
                return match aln_mix::merge(&of_program, indices) {
                    Err(aln_mix::MixError::NcbiAborts | aln_mix::MixError::NcbiNullSecondRow) => {
                        Ok(Some(MergeStop::Aborts))
                    }
                    _ => Err(merge_error(hsps, error)),
                };
            }
            // Else a match of the query's own Bioseq's row alone that comes to a row the merge left
            // without a start has NCBI write through a null row (SIGSEGV; blast_formatter row
            // kb12h_tn_a700_db_1): as the abort, NCBI does not survive the section.
            Err(aln_mix::MixError::NcbiAborts | aln_mix::MixError::NcbiNullSecondRow) => {
                return Ok(Some(MergeStop::Aborts))
            }
            Err(aln_mix::MixError::NcbiThrows(_)) => return Ok(Some(MergeStop::Throws)),
            // Every other end of a section with the query's own Bioseq (a `MergeFailure` that the
            // arms above leave: TBLASTX's, whose two rows share a sequence, and one that also has a
            // subject's Bioseq of the other molecule): the writer's error, one text for this check
            // and the writer.
            Err(error) => return Err(merge_error(hsps, error)),
        }
    }
    Ok(None)
}

/// Whether NCBI BLAST+'s merge of the section of `hsps` frees a segment that it still reads
/// (`aln_mix::MixError::NcbiFreesSegment`): with a BLASTX HSP of length 0
/// (`HspStrands::no_widths`, in the first group) or a BLASTP one (a segment of length 0), the
/// merge's split of a segment of letters of its query row at a length of 0 (`aln_mix::Mix::place`),
/// or `FillUnalignedRegions` replacing the last reference to a segment of length 0 that
/// `m_Segments` lists (`aln_mix::Mix::fill_unaligned_regions`). The groups are merged in order, all
/// before the section's first byte (`write_section`), so the first group's merge comes first; only
/// a group with such an HSP is merged here (only such HSPs make segments of length 0). The program
/// asks it before any byte of the call's reports, as `merge_stop`, and refuses the report there
/// (PD-LOSAT-NCBI-DEFECTS rule 3): what NCBI writes before its crash is what its stream had
/// flushed.
pub(crate) fn section_frees(hsps: &Hsps) -> io::Result<bool> {
    for indices in hsps.groups().iter() {
        // Only an HSP with a segment of length 0 makes the merge free one: BLASTX's of length 0
        // (`no_widths`) and BLASTP's `-ungapped` one (`Hsps::push_dense_seg` of a Dense-seg of
        // one segment of length 0).
        if !indices.iter().any(|&index| {
            let hsp = hsps.hsp(index);
            hsp.strands.no_widths || hsp.segments.iter().any(|segment| segment.len == 0)
        }) {
            continue;
        }
        match aln_mix::merge(hsps, indices) {
            Ok(_) | Err(aln_mix::MixError::NcbiThrows(_)) => {}
            Err(aln_mix::MixError::NcbiFreesSegment) => return Ok(true),
            Err(aln_mix::MixError::NcbiAborts) => {
                return Err(internal(
                    "a section of length 0 matches that NCBI BLAST+ aborts on",
                ))
            }
            // Only a section that mixes the widths or the frames gets there: psiblast's makes no
            // segment of length 0 (`write_unreadable_section`), and blast_formatter refuses an
            // archive's before the object's first byte (`refuse_other_row_merge`).
            Err(error) => return Err(merge_error(hsps, error)),
        }
    }
    Ok(false)
}

/// `SAlnRowInfo`: what `x_PrepareRowData` makes of each row.
struct RowData {
    sequence: Vec<Vec<u8>>,
    strings: Vec<aln_vec::RowString>,
    /// The rows' positions that their `strings` hold escaped (empty for every ordinary input).
    wide: aln_vec::WideRows,
    labels: Vec<Vec<u8>>,
    row_rng: Vec<(i64, i64)>,
    /// `masked_regions` and `frame`: each row's masks as alignment ranges with their frames, by
    /// the row's sequence (`masks`), and the frame of the row, whose masks it shows
    /// (`x_OutputSeq`); `None` for a subject's row of width 3, whose frame no mask of a subject
    /// has.
    masked: Vec<Option<(usize, i8)>>,
    masks: Vec<Vec<(i64, i64, i8)>>,
    /// The alignment columns of the feature of the section's decoration on each row
    /// (`x_GetQueryFeatureList`, `query_feature_columns`): the query's row and each row whose
    /// Seq-id matches the query's (`Sequences::rows_match`); empty without a feature.
    features: Vec<Option<(i64, i64)>>,
    max_id_len: usize,
    max_start_len: usize,
}

/// `x_PrepareRowData` for these formats: no statistics, no sequence labels, and the one feature of
/// `decoration` (PHI-BLAST's pattern occurrence, `phi_round::PatternRow`; `pairwise::PlainRows`
/// has none) on each row whose Seq-id matches the query's (`features`): the query's row, and a
/// subject's whose id is the query's (the query's record read as a subject too). Its id widens
/// the ids' column (`max_id_len`) where it meets a row (`query_feature_columns`), the rows of
/// every line with it: a pattern line and query-anchored rows of ids shorter than `pattern` (7
/// letters) are written as NCBI writes them.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1239
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1369-1378
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1242-1250
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1269-1283
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-422 (`s_GetFrame`)
/// A row whose width in the merged map is 3 (`GetWidth`) has a frame of 1 to 3 or -1 to -3, every
/// other row 0, whatever the program: the query's row of a BLASTX section whose merge sets no
/// widths (its only subject the query's own nucleotide Bioseq, `aln_mix`) has the frame 0 and shows
/// none of the query's masks of a frame. The query's row of width 3 (a translated query's with
/// protein subjects, TBLASTX's, a nucleotide query row of a BLASTP section in `blast_formatter`,
/// `Hsps::set_other_query_row`) has `s_GetFrame`'s frame of its positions and shows the query's
/// masks of that frame. On the plus strand it is the frame of its first position (`GetSeqStart`;
/// the frame +1 for a position divisible by 3): in a group of a plus frame the group's (every HSP
/// of the group starts in it), and in the first group also where that position is a BLASTX HSP's of
/// length 0 of another frame (`HspStrands::no_widths`) or the BLASTP section's. A merge with
/// `fPreserveRows` puts its first row on the plus strand; only one with `fForceTranslation`
/// (BLASTX's minus frames, TBLASTX) can put it on the minus strand, where it is the frame of its
/// last position (`GetSeqStop`) counted from the end of the query's record (`query_length`, given
/// to `Hsps::of_translated_query` and `Hsps::of_translated_nucleotides`): that of the HSP whose
/// query row ends the row, also where it is not the group's (an HSP whose query row starts with a
/// gap is in the group of the record's length, `HspStrands::master_frame`; `query_row_frame`). The
/// subjects' masks have none (`Mask`), so `x_OutputSeq` (where `locFrame` equals `frame`) shows
/// none on a subject's row of width 3 (TBLASTN's, TBLASTX's).
///
/// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:483-489
/// (`m_PositiveStrand` of the first row: `aln_mix::Mix::place`.)
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2496-2503
/// (`x_OutputSeq` lowers a mask's columns on a row of its id whose frame is the mask's.)
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1363-1370
/// (`maxStartLen` is the width of the largest 0-based position, which the 1-based numbers
/// printed can exceed by one digit.)
fn prepare_rows<D: super::pairwise::RowDecoration>(
    map: &AlnMap<'_>,
    line_length: usize,
    query_length: usize,
    sequences: &dyn Sequences,
    decoration: &D,
) -> io::Result<RowData> {
    let num_rows = map.num_rows();
    let mut data = RowData {
        sequence: Vec::with_capacity(num_rows),
        strings: Vec::with_capacity(num_rows),
        wide: aln_vec::WideRows::default(),
        labels: Vec::with_capacity(num_rows),
        row_rng: Vec::with_capacity(num_rows),
        masked: Vec::with_capacity(num_rows),
        masks: Vec::new(),
        features: Vec::new(),
        max_id_len: 0,
        max_start_len: 0,
    };
    // The index of each sequence's list in `data.masks`, made once for the section. (Fx: a row's
    // key is hashed once per row of every report of these formats; nothing iterates the map.)
    let mut lists: FxHashMap<SeqKey, usize> = FxHashMap::default();
    let mut intervals = Vec::new();
    for row in 0..num_rows {
        let key = map.seq_key(row);
        data.row_rng.push(map.seq_aln_range(row));
        let mut string =
            map.whole_aln_seq_string(row, line_length as u32, sequences, &mut data.wide)?;
        data.sequence.push(std::mem::take(&mut string.buffer));
        data.strings.push(string);
        let mut label = Vec::new();
        sequences.label(key, &mut label);
        data.max_id_len = data.max_id_len.max(label.len());
        data.labels.push(label);
        let max_cood = map.seq_start(row).max(map.seq_stop(row));
        let max_cood_len = max_cood.checked_ilog10().map_or(1, |d| d as usize + 1);
        data.max_start_len = data.max_start_len.max(max_cood_len);
        // The rows of one sequence have one list (`x_FillLocList` of its masks), whose masks of
        // the row's frame a row shows.
        let index = *lists.entry(key).or_insert_with(|| {
            intervals.clear();
            sequences.masks(key, &mut intervals);
            data.masks.push(fill_loc_list(
                map,
                key,
                |a, b| sequences.rows_match(a, b),
                &intervals,
            ));
            data.masks.len() - 1
        });
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1273-1279
        // (`frame[row]`: of the row's width in the merged map, not the program's.)
        let frame = if map.width(row) != 3 {
            Some(0)
        } else if row != 0 {
            None
        } else {
            Some(query_row_frame(map, query_length))
        };
        data.masked.push(frame.map(|frame| (index, frame)));
    }
    if let Some(positions) = decoration.query_positions() {
        let query = map.seq_key(0);
        data.features = (0..num_rows)
            .map(|row| {
                if sequences.rows_match(query, map.seq_key(row)) {
                    query_feature_columns(map, row, positions)
                } else {
                    None
                }
            })
            .collect();
        if data.features.iter().any(Option::is_some) {
            data.max_id_len = data.max_id_len.max(D::FEATURE_ID.len());
        }
    }
    Ok(data)
}

/// `s_GetFrame` of the query's row (row 0) of width 3 in the merged map `map`, of a query whose
/// record has `query_length` letters: on the plus strand the frame of its first position
/// (`GetSeqStart`), on the minus strand that of its last position (`GetSeqStop`) counted from the
/// record's end, `-((length - stop - 1) % 3 + 1)` (a signed remainder, as NCBI's `int`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:411-422
fn query_row_frame(map: &AlnMap<'_>, query_length: usize) -> i8 {
    if map.is_positive_strand(0) {
        (map.seq_start(0) % 3) as i8 + 1
    } else {
        let from_end = query_length as i64 - map.seq_stop(0) as i64 - 1;
        -((from_end % 3) as i8 + 1)
    }
}

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4291-4338
/// A mask goes to the columns of the first row whose Seq-id matches the mask's (its sequence
/// `key`'s: `rows_match`, `CSeq_id::Match`) and whose letters it meets (on a minus-strand row its
/// end is the first column), and `x_OutputSeq` puts those columns in lower case in every row of
/// that sequence of frame 0: a subject's mask spreads to the same columns of its other HSPs' rows,
/// also of the other strand (PD-LOSAT-NCBI-DEFECTS rule 2, DECISIONS T3-6). A row of another
/// sequence whose id matches takes the masks that it meets first: the query's row, the first, a
/// subject's whose id matches the query's (the rows of a record read as the query and as a
/// subject too), and a row of a subject whose id matches the query's takes the query's masks that
/// miss the rows before it (line RG-KB item 12d).
fn fill_loc_list(
    map: &AlnMap<'_>,
    key: SeqKey,
    rows_match: impl Fn(SeqKey, SeqKey) -> bool,
    masks: &[Mask],
) -> Vec<(i64, i64, i8)> {
    let mut list = Vec::new();
    // Whether the id of another sequence's rows matches the mask's, asked once for each sequence
    // whose rows a mask meets before its own.
    let mut asked: FxHashMap<SeqKey, bool> = FxHashMap::default();
    let mut matches = |row_key: SeqKey| {
        row_key == key
            || *asked
                .entry(row_key)
                .or_insert_with(|| rows_match(key, row_key))
    };
    for &(from, to, frame) in masks {
        let (from, to) = (u64::from(from), u64::from(to));
        for row in 0..map.num_rows() {
            if map.seq_start(row) <= to && from <= map.seq_stop(row) && matches(map.seq_key(row)) {
                let (first, last) = if map.is_positive_strand(row) {
                    (from, to)
                } else {
                    (to, from)
                };
                list.push((
                    i64::from(map.aln_pos_from_seq_pos(row, first)),
                    i64::from(map.aln_pos_from_seq_pos(row, last)),
                    frame,
                ));
                break;
            }
        }
    }
    list
}

/// The masks of an outfmt 0 HSP's two rows, the query's and the subject's
/// (`alnRoInfo->masked_regions[row]`): each row's `x_FillLocList` list (`fill_row_loc_list`, in
/// the masks' order, not merged, each with its frame) and the row's frame (`x_OutputSeq`'s
/// `frame`), which `output_seq` reads. A translated query's row (BLASTX, TBLASTX) holds only the
/// masks of its frame: `x_OutputSeq` passes over a mask of another frame, so the list without
/// them writes the same row. The rows' builder keeps one for all its rows (a loop's, a worker's)
/// and, for each row, sets the row's list, puts the row's masked letters in lower case
/// (`lower_row`) and leaves the list to the next row: no `PairwiseHit` holds one (`output_seq`).
#[derive(Debug, Clone, Default)]
pub(crate) struct HspMasks {
    lists: [Vec<(i64, i64, i8)>; 2],
    frames: [i8; 2],
    // No NCBI counterpart: the buffers of the rows' work, kept from row to row with the lists, so
    // that a masked row allocates nothing once they have grown (callgrind of TBLASTX with
    // `-lcase_masking`, line RG item T4a1 F1): the masks that `add_meeting` found for the next
    // `set_row_met`, each with its place in its list, and the gap runs of the row that
    // `fill_row_loc_list` places masks on.
    met: Vec<(u32, Mask)>,
    gaps: [Vec<(u32, u32)>; 2],
}

impl HspMasks {
    /// Row `row`'s list and frame for `output_seq`; `None` when no mask meets the row.
    #[inline(always)]
    pub(crate) fn row(&self, row: usize) -> Option<(&[(i64, i64, i8)], i8)> {
        let list = &self.lists[row];
        (!list.is_empty()).then_some((&list[..], self.frames[row]))
    }

    /// The rows' lists and frames alone, without the buffers: the entry of the HSP in the table
    /// of `-html`'s spans (`report::pairwise::HtmlRowMasks`), which the rows' builder copies once
    /// it has set the HSP's rows (after `clear`, so that a row it does not set has no list).
    pub(crate) fn copy_rows(&self) -> HspMasks {
        HspMasks {
            lists: self.lists.clone(),
            frames: self.frames,
            ..HspMasks::default()
        }
    }

    /// Sets row `row`'s list and frame to those of `other`'s row `row`: the entry of the HSP in
    /// the table of `-html`'s spans (`copy_rows`) for a row that a later pass of the builder sets
    /// (BLASTX's subject rows, `x_soft_subject::x_set_subject_row_masks`).
    pub(crate) fn copy_row_from(&mut self, row: usize, other: &HspMasks) {
        self.lists[row].clone_from(&other.lists[row]);
        self.frames[row] = other.frames[row];
    }

    /// Empties both rows' lists (and the masks of `add_meeting`), for an HSP whose rows may not
    /// both be set (`set_row`).
    pub(crate) fn clear(&mut self) {
        for list in &mut self.lists {
            list.clear();
        }
        self.met.clear();
    }

    /// Sets row `row`'s list to the masks `masks` of its sequence, each at the columns of the first
    /// row of the HSP that it meets among the row itself (`own`) and the other row (`other`, given
    /// where the two rows' Seq-ids match: `seqid::relation::RowPairs`), in the rows' order
    /// (`fill_row_loc_list`), and its frame to `frame`.
    pub(crate) fn set_row<O: Fn(usize) -> bool, T: Fn(usize) -> bool>(
        &mut self,
        row: usize,
        frame: i8,
        own: LocRow<'_, O>,
        other: Option<LocRow<'_, T>>,
        masks: impl IntoIterator<Item = Mask>,
    ) {
        let list = &mut self.lists[row];
        list.clear();
        if row == 0 {
            fill_row_loc_list(Some(&own), other.as_ref(), masks, &mut self.gaps, list);
        } else {
            fill_row_loc_list(other.as_ref(), Some(&own), masks, &mut self.gaps, list);
        }
        self.frames[row] = frame;
    }

    /// Adds the masks of `seek` that meet `low..=high`, or the range `also` (the other row's,
    /// `set_row`), as `mask(from, to)`, to the masks of the next `set_row_met`, after those added
    /// before, in the order of `seek`'s list, each once.
    pub(crate) fn add_meeting<P: Copy + Ord>(
        &mut self,
        seek: &MaskSeek<P>,
        low: P,
        high: P,
        also: Option<(P, P)>,
        mask: impl Fn(P, P) -> Mask,
    ) {
        let start = self.met.len();
        seek.for_each_meeting(low, high, |from, to, index| {
            self.met.push((index, mask(from, to)));
        });
        let Some((low, high)) = also else {
            self.met[start..].sort_unstable_by_key(|&(index, _)| index);
            return;
        };
        seek.for_each_meeting(low, high, |from, to, index| {
            self.met.push((index, mask(from, to)));
        });
        self.met[start..].sort_unstable_by_key(|&(index, _)| index);
        // A mask that meets both ranges was added twice.
        let mut kept = start;
        for at in start..self.met.len() {
            if at == start || self.met[at].0 != self.met[kept - 1].0 {
                self.met[kept] = self.met[at];
                kept += 1;
            }
        }
        self.met.truncate(kept);
    }

    /// `set_row` of the masks added by `add_meeting` since the last `set_row_met`.
    pub(crate) fn set_row_met<O: Fn(usize) -> bool, T: Fn(usize) -> bool>(
        &mut self,
        row: usize,
        frame: i8,
        own: LocRow<'_, O>,
        other: Option<LocRow<'_, T>>,
    ) {
        let list = &mut self.lists[row];
        list.clear();
        let masks = self.met.iter().map(|&(_, mask)| mask);
        if row == 0 {
            fill_row_loc_list(Some(&own), other.as_ref(), masks, &mut self.gaps, list);
        } else {
            fill_row_loc_list(other.as_ref(), Some(&own), masks, &mut self.gaps, list);
        }
        self.met.clear();
        self.frames[row] = frame;
    }

    /// Puts row `row`'s masked letters of the whole row `letters` in lower case (`output_seq`
    /// of every column, without `html`): the rows of the hit records that the library API and
    /// the Web adapter hand out show their masks so.
    pub(crate) fn lower_row(&self, row: usize, letters: &mut [u8]) {
        if let Some((list, frame)) = self.row(row) {
            lower_masked(letters, 0, list, frame);
        }
    }
}

// No NCBI counterpart: the masks of one list (a frame of a query, a subject's shown masks)
// arranged for the scans of outfmt 0's rows. The masks are sorted by start, and the running
// maximum of their ends lets a row's scan start at the first mask that can reach the row and stop
// at the first that starts after it. A scan of the whole list for every row costs masks × HSPs:
// in TBLASTX of two ~650 kb genomes it was most of the rows' time (`LOSAT_X_TBXMASKSEEK`,
// graduated 2026-10-27). Each mask keeps its place in the list, the order of the masks a row
// hands to `x_FillLocList` (`HspMasks::set_row`).
/// The masks of one list, sorted by start, for the rows that take the masks that meet them.
#[derive(Debug, Clone)]
pub(crate) struct MaskSeek<P> {
    /// The masks `(from, to, index)` (`from..=to`), `index` the mask's place in the list.
    ranges: Vec<(P, P, u32)>,
    /// `ends_max[i]`: the largest end of `ranges[..=i]` (non-decreasing).
    ends_max: Vec<P>,
}

impl<P: Copy + Ord> MaskSeek<P> {
    /// The masks `masks` (`from..=to` each), in the list's order.
    pub(crate) fn new(masks: impl IntoIterator<Item = (P, P)>) -> Self {
        let mut ranges: Vec<(P, P, u32)> = masks
            .into_iter()
            .zip(0..)
            .map(|((from, to), index)| (from, to, index))
            .collect();
        ranges.sort_unstable();
        let mut ends_max: Vec<P> = Vec::with_capacity(ranges.len());
        for &(_, to, _) in &ranges {
            let max = ends_max.last().map_or(to, |&last| last.max(to));
            ends_max.push(max);
        }
        Self { ranges, ends_max }
    }

    /// Calls `found(from, to, index)` for each mask that meets `low..=high`, by start: the masks
    /// a scan of the whole list keeps (unit test `tests_t4a1::mask_seek_keeps_the_full_scan`).
    /// The caller puts them back into the list's order (by `index`).
    #[inline(always)]
    pub(crate) fn for_each_meeting(&self, low: P, high: P, mut found: impl FnMut(P, P, u32)) {
        let first = self.ends_max.partition_point(|&end| end < low);
        for &(from, to, index) in &self.ranges[first..] {
            if from > high {
                break;
            }
            if to < low {
                continue;
            }
            found(from, to, index);
        }
    }

    /// The masks `(from, to, index)`, by start.
    #[cfg(test)]
    pub(crate) fn ranges(&self) -> &[(P, P, u32)] {
        &self.ranges
    }
}

/// One row of an HSP's own alignment of two rows (outfmt 0, `HspAlnVec`) as `x_FillLocList` reads
/// it (`fill_row_loc_list`): `letters` are its columns, `residue(column)` says whether a column
/// holds a residue (not a gap), `seq_range` is its first and last position (`GetSeqStart`,
/// `GetSeqStop`: 0-based, in its sequence's coordinates, which `x_FillLocList` compares with the
/// masks' as they are; nucleotides for a row of width 3, three a residue), `plus` its strand and
/// `width` its width.
#[derive(Clone, Copy)]
pub(crate) struct LocRow<'a, R> {
    pub(crate) letters: &'a [u8],
    pub(crate) residue: R,
    pub(crate) seq_range: (u64, u64),
    pub(crate) plus: bool,
    pub(crate) width: u32,
}

impl<'a, R> LocRow<'a, R> {
    /// The row `letters` (`residue` as above, `width` its width) of a hit whose positions run from
    /// `ends.0` to `ends.1` (1-based, in the row's order, as the hit writes them): down from the
    /// high end on the minus strand (the subject row of a minus-strand BLASTN HSP in
    /// blast_formatter, a TBLASTN row of a minus frame). `seq_range` is the span of the two ends
    /// and `plus` whether they ascend; a row of one residue maps every position to its column on
    /// either strand. The one rule of a row's range and strand from a hit's ends.
    #[inline]
    pub(crate) fn of_ends(letters: &'a [u8], residue: R, ends: (usize, usize), width: u32) -> Self {
        let (first, last) = (ends.0 as u64, ends.1 as u64);
        LocRow {
            letters,
            residue,
            seq_range: (first.min(last) - 1, first.max(last) - 1),
            plus: first <= last,
            width,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4294-4337
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
/// Whether the letter `letter` of a row (`LocRow::residue`) holds a residue: neither the gap
/// character nor the end character, a space, which blast_formatter's rows hold in the columns
/// outside the row's range (`AlnMap::whole_aln_row`: both-gap segments at an HSP's ends, a
/// Smith-Waterman alignment's end gaps). `x_FillLocList` places a mask by `GetAlnPosFromSeqPos`,
/// which counts the row's segments with letters: neither column is one of them. A row's `-` that is
/// a residue (a stored `-`, a filled column) is its builder's to add.
#[inline(always)]
pub(crate) fn holds_residue(letter: u8) -> bool {
    !matches!(letter, b'-' | b' ')
}

/// The `other` row of `HspMasks::set_row` of a pair whose rows' Seq-ids do not match, in the tests:
/// none.
#[cfg(test)]
pub(crate) const NO_ROW: Option<LocRow<'static, fn(usize) -> bool>> = None;

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-686
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
/// Whether a column of a pairwise hit's shown row `letters` holds a residue as `x_FillLocList`
/// counts it (`LocRow::residue`): a letter that `holds_residue`, or the `-` at one of
/// the columns `stored` (in order: residues that the row shows as `-`,
/// `PairwiseHit::query_stored_gaps`, `subject_stored_gaps`, `row_letters::shown_gap_columns`).
/// `x_FillLocList` places a mask by the Seq-align's map (`GetAlnPosFromSeqPos`, from the
/// Dense-seg's starts and lengths), where those columns are residues of the row whatever the
/// Bioseq read for it holds. This is the rule for a row whose `-` can be a residue; a row builder
/// with no stored columns tests `holds_residue`, which is this with `stored` empty.
#[inline(always)]
pub(crate) fn shown_residue<'a>(
    letters: &'a [u8],
    stored: &'a crate::report::row_letters::ColumnRuns,
) -> impl Fn(usize) -> bool + Copy + 'a {
    move |column: usize| holds_residue(letters[column]) || stored.contains(column as u32)
}

impl<R: Fn(usize) -> bool> LocRow<'_, R> {
    /// Whether the mask `from..=to` meets the row's range (`IntersectingWith`).
    #[inline(always)]
    fn meets(&self, from: u64, to: u64) -> bool {
        !(to < self.seq_range.0 || from > self.seq_range.1)
    }

    /// The columns of the mask `from..=to`'s two ends on the row (`GetAlnPosFromSeqPos` with
    /// `eBackwards` and `try_reverse_dir`: the column of the residue that holds the position, or
    /// of the row's first or last residue for a position outside the row; on a minus-strand row
    /// its end is the first column). `last` is the index of the row's last residue and `gaps`
    /// its gap runs (`gap_runs`), found when the first mask lands on the row; `None` for a row
    /// without residues. Inlined in each arm of `fill_row_loc_list`: out of line, BLASTN `-db`
    /// outfmt 0 with DUST masks ran 0.2 % more instructions (RG-KB 12d A/B).
    #[inline(always)]
    fn columns(
        &self,
        from: u64,
        to: u64,
        last: &mut Option<Option<u32>>,
        gaps: &mut Vec<(u32, u32)>,
    ) -> Option<(i64, i64)> {
        let last = *last.get_or_insert_with(|| {
            gap_runs(self.letters.len(), &self.residue, gaps).checked_sub(1)
        });
        let last = last?;
        let (lo, hi) = self.seq_range;
        let (plus, width) = (self.plus, self.width);
        let column = |pos: u64| -> i64 {
            // The residues before the position's in the row's direction: none before the row,
            // the row's last residue past it.
            let span = if plus {
                pos.saturating_sub(lo)
            } else {
                hi.saturating_sub(pos)
            };
            let index = if width == 1 {
                span.min(u64::from(last)) as u32
            } else {
                let limit = u64::from(last) * u64::from(width);
                if span >= limit {
                    last
                } else {
                    (span as u32) / width
                }
            };
            // The gap columns before the residue: those of the runs after `index` residues or
            // fewer.
            let runs = gaps.partition_point(|&(residues, _)| residues <= index);
            let gap_columns = runs.checked_sub(1).map_or(0, |run| gaps[run].1);
            i64::from(index + gap_columns)
        };
        let (first, end) = if plus { (from, to) } else { (to, from) };
        Some((column(first), column(end)))
    }
}

/// `x_FillLocList` (`fill_loc_list`) of one row's list of an HSP's own alignment of two rows
/// (outfmt 0, `HspAlnVec`), from the rows' letters: each mask of `masks` goes to the columns of
/// the first row of `first` and `second` (the rows whose Seq-ids match the mask's, in the rows'
/// order: the row itself, and the other row where the two rows' ids match) whose range it meets
/// (`LocRow::columns`); masks that miss them are left out. The same columns as `fill_loc_list`
/// gives over the HSP's `CAlnMap` (unit tests `tests_t4a1::row_loc_list_matches_fill_loc_list` and
/// `pair_loc_list_matches_fill_loc_list`), without making the map: a row of a pairwise alignment
/// holds its positions without a break, so a position's residue is its count from the row's first
/// position, and the residue's column that count plus the gap columns before it (`gap_runs`, in
/// `gaps`, one buffer for each of the two rows).
pub(crate) fn fill_row_loc_list<A: Fn(usize) -> bool, B: Fn(usize) -> bool>(
    first: Option<&LocRow<'_, A>>,
    second: Option<&LocRow<'_, B>>,
    masks: impl IntoIterator<Item = Mask>,
    gaps: &mut [Vec<(u32, u32)>; 2],
    out: &mut Vec<(i64, i64, i8)>,
) {
    let [first_gaps, second_gaps] = gaps;
    // Each row's last residue, found when the first mask lands on it.
    let (mut first_last, mut second_last) = (None, None);
    for (from, to, frame) in masks {
        let (from, to) = (u64::from(from), u64::from(to));
        let columns = match (first, second) {
            (Some(row), _) if row.meets(from, to) => {
                row.columns(from, to, &mut first_last, first_gaps)
            }
            (_, Some(row)) if row.meets(from, to) => {
                row.columns(from, to, &mut second_last, second_gaps)
            }
            _ => continue,
        };
        if let Some((start, end)) = columns {
            out.push((start, end, frame));
        }
    }
}

// No NCBI counterpart: the gap runs of a row (`fill_row_loc_list`), which place a residue at its
// column without a column for every residue. A row without gaps has none, and a builder whose
// rows hold none (`residue` always true: TBLASTX) compiles to no scan.
/// The runs of the columns `0..columns` that hold no residue (`residue(column)` false) in
/// `gaps`, which it empties first: each as the count of the residues before the run and the
/// count of the gap columns up to the run's end. Returns the count of the residues.
fn gap_runs(columns: usize, residue: impl Fn(usize) -> bool, gaps: &mut Vec<(u32, u32)>) -> u32 {
    gaps.clear();
    let mut gap_columns = 0u32;
    let mut in_run = false;
    for column in 0..columns {
        if residue(column) {
            in_run = false;
            continue;
        }
        gap_columns += 1;
        match gaps.last_mut() {
            Some(run) if in_run => run.1 = gap_columns,
            _ => gaps.push((column as u32 + 1 - gap_columns, gap_columns)),
        }
        in_run = true;
    }
    columns as u32 - gap_columns
}

/// `x_OutputSeq`'s lower case (cited at `output_seq`) of the letters `letters` of the columns
/// from `start` on: the columns of the masks of `masks` with the row's frame `row_frame`.
#[inline]
fn lower_masked(letters: &mut [u8], start: i64, masks: &[(i64, i64, i8)], row_frame: i8) {
    let end = start + letters.len() as i64 - 1;
    for &(from, to, _) in masks.iter().filter(|&&(_, _, frame)| frame == row_frame) {
        let (lo, hi) = (from.max(start), to.min(end));
        if lo <= hi {
            letters[(lo - start) as usize..=(hi - start) as usize].make_ascii_lowercase();
        }
    }
}

/// `x_OutputSeq` of an outfmt 0 row's line (`report::pairwise::write_hsp_rows`) written to
/// `writer`: `output_seq` in `buffer`, or, without masks (`masks` `None`: a row that no mask
/// meets, or one that holds its masks in lower case), its letters as they are, what
/// `output_seq` makes of them.
#[inline(always)]
pub(crate) fn write_output_seq<W: io::Write + ?Sized>(
    writer: &mut W,
    buffer: &mut Vec<u8>,
    sequence: &[u8],
    start: usize,
    len: usize,
    masks: Option<(&[(i64, i64, i8)], i8)>,
    html: bool,
) -> io::Result<()> {
    if masks.is_none() {
        let end = (start + len).min(sequence.len());
        return writer.write_all(&sequence[start.min(end)..end]);
    }
    buffer.clear();
    output_seq(buffer, sequence, start, len, masks, html);
    writer.write_all(buffer)
}

/// `x_DisplayRowData`: the lines of `line_length` columns; where an insertion's read of the
/// line of index `k` throws (`end`, `GroupEnd::Block(k)`, `Sequences::group_end`), the lines
/// before that one: NCBI builds each line in a string of its own before it writes it
/// (showalign.cpp:1459-1468), and the group's `catch` takes the throw.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1428-1468
/// (`j` stays below 2^31: an alignment of more than 2^30 columns would make NCBI's `int` wrap.
/// An alignment of no columns, the merge of BLASTX HSPs of length 0 alone, ends at `TSeqPos`
/// 4294967295, which `(int)` makes -1: no line.)
fn display_rows<W: Write + ?Sized, D: super::pairwise::RowDecoration>(
    writer: &mut W,
    map: &AlnMap<'_>,
    (view, line_length): (View, usize),
    mut rows: RowData,
    sequences: &dyn Sequences,
    decoration: &D,
    end: Option<GroupEnd>,
) -> io::Result<()> {
    let mut aln_stop = i64::from(map.aln_stop() as i32);
    if let Some(GroupEnd::Block(block)) = end {
        // The last column of the lines before line `block` (`j` below it).
        aln_stop = aln_stop.min((block as i64).saturating_mul(line_length as i64) - 1);
    }
    let mut prev_stop = vec![0i64; map.num_rows()];
    let mut out = Vec::new();
    let mut j = 0i64;
    while j <= aln_stop {
        out.clear();
        display_row_data_set(
            &mut out,
            map,
            view,
            line_length,
            &mut rows,
            j,
            &mut prev_stop,
            sequences,
            decoration,
        )?;
        writer.write_all(&out)?;
        j += line_length as i64;
    }
    Ok(())
}

/// Appends `n` spaces (`CAlignFormatUtil::AddSpace`).
fn add_space(out: &mut Vec<u8>, n: usize) {
    out.extend(std::iter::repeat_n(b' ', n));
}

/// `x_DisplayRowDataSet`: one line of every row that has letters on it, then a blank line.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1477-1554
/// The identity test reads the letters before any mask puts them in lower case (`x_OutputSeq`
/// masks a copy), so a masked identical letter is a `.`. The label is the whole id
/// (`x_DisplaySequenceIDForQueryAnchored` without HTML, alignment statistics or sequence
/// property labels). The feature row of `decoration` (`write_feature_line`, where the feature
/// meets the line) is above the query's row (row 0) and below each other row of the feature (a
/// subject's whose Seq-id matches the query's, `prepare_rows`), after its inserts.
#[allow(clippy::too_many_arguments)]
fn display_row_data_set<D: super::pairwise::RowDecoration>(
    out: &mut Vec<u8>,
    map: &AlnMap<'_>,
    view: View,
    line_length: usize,
    rows: &mut RowData,
    aln_start: i64,
    prev_stop: &mut [i64],
    sequences: &dyn Sequences,
    decoration: &D,
) -> io::Result<()> {
    let (actual_line_len, cur_range) = line_range(map, aln_start, line_length);
    for row in 0..map.num_rows() {
        if has_sequence(cur_range, rows.row_rng[row]) {
            let end = rows.strings[row]
                .front_right(row, &rows.wide)
                .map(|value| AlignRow::of(row).one_based(value))
                .ok_or_else(|| internal("a row has no coordinates for a line"))?;
            let start = rows.strings[row]
                .front_left(row, &rows.wide)
                .map(|value| AlignRow::of(row).one_based(value))
                .ok_or_else(|| internal("a row has no coordinates for a line"))?;
            if row > 0 && view.identity {
                let (query, others) = rows.sequence.split_at_mut(1);
                let letters = &mut others[row - 1];
                let stop = (aln_start as usize + actual_line_len).min(letters.len());
                for index in aln_start as usize..stop {
                    if letters[index] == query[0][index] && letters[index].is_ascii_alphabetic() {
                        letters[index] = b'.';
                    }
                }
            }
            if row == 0 && decoration.query_positions().is_some() {
                write_feature_line::<D>(out, rows, row, cur_range);
            }
            out.extend_from_slice(&rows.labels[row]);
            display_sequence_line(
                out,
                rows,
                row,
                start,
                end,
                aln_start,
                actual_line_len,
                prev_stop[row],
                view.html,
            );
            if view.anchored {
                display_inserts(
                    out,
                    map,
                    rows,
                    row,
                    aln_start,
                    actual_line_len,
                    line_length,
                    sequences,
                )?;
            }
            if row > 0 && decoration.query_positions().is_some() {
                write_feature_line::<D>(out, rows, row, cur_range);
            }
            prev_stop[row] = end;
        }
        rows.strings[row].pop_line(row, &mut rows.wide);
    }
    out.push(b'\n');
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1478-1492
/// The line of `x_DisplayRowDataSet` that starts at the alignment's column `aln_start`: its
/// columns (`actualLineLen`: `line_length`, fewer on the alignment's last line) and their range
/// (`curRange`). One owner for the writer (`display_row_data_set`) and the reads of the display
/// (`display_reads`).
#[inline(always)]
fn line_range(map: &AlnMap<'_>, aln_start: i64, line_length: usize) -> (usize, (i64, i64)) {
    let aln_stop = i64::from(map.aln_stop());
    let actual_line_len = if aln_stop - aln_start + 1 < line_length as i64 {
        (aln_stop - aln_start + 1) as usize
    } else {
        line_length
    };
    (
        actual_line_len,
        (aln_start, aln_start + actual_line_len as i64 - 1),
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1498-1503
/// Whether a row whose alignment range is `row_range` (`rowRng`, `AlnMap::seq_aln_range`) has
/// letters on the line of the range `cur_range` (`line_range`): `hasSequence`, the rows that
/// `x_DisplayRowDataSet` writes and whose insertions it shows.
#[inline(always)]
fn has_sequence(cur_range: (i64, i64), (from, to): (i64, i64)) -> bool {
    cur_range.0 <= to && from <= cur_range.1
}

/// The alignment columns of the query positions `from..=to` (0-based) of a feature on row `row`,
/// one whose Seq-id matches the query's (`x_GetQueryFeatureList`: the query's own positions,
/// also on a subject's row), `None` where the row has no feature: the positions clipped to the
/// row's (`GetSeqStart`, `GetSeqStop`) and taken to the alignment's columns through the row
/// (`GetAlnPosFromSeqPos` with its default `eNone`: -1 for a position outside the row's letters
/// or in an insertion of the anchored map), a feature only where the last is not before the
/// first: positions left of the row's range (the last is -1) have none, also on a subject's row.
/// A first column of -1 (positions right of the row's range, or a first letter in an insertion)
/// is none too: there NCBI writes one byte before its feature's string (`x_SetFeatureInfo`),
/// undefined behaviour (NCBI BLAST+ 2.17.0 aborted in our runs, on rows of 130 columns):
/// LOSAT's none there is an approved exception, PD-LOSAT-NCBI-DEFECTS exception #2276; none is
/// also NCBI's own result for the positions left of the row. A minus-strand row has none here:
/// PHI-BLAST's sequences are proteins. The one test of the feature's rows (`write_feature_line`)
/// and of its id's width (`prepare_rows`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4349-4389
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2962-2964
/// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:202-204
fn query_feature_columns(
    map: &AlnMap<'_>,
    row: usize,
    (from, to): (u32, u32),
) -> Option<(i64, i64)> {
    if !map.is_positive_strand(row) {
        return None;
    }
    let aln_from =
        i64::from(map.aln_pos_from_seq_pos_none(row, u64::from(from).max(map.seq_start(row))));
    let aln_to =
        i64::from(map.aln_pos_from_seq_pos_none(row, u64::from(to).min(map.seq_stop(row))));
    (0 <= aln_from && aln_from <= aln_to).then_some((aln_from, aln_to))
}

/// The feature row of row `row` on the line of columns `line` (`x_PrintFeatures`), where the
/// row's feature (`RowData::features`) meets it: `x_SetFeatureInfo`'s string of the alignment's
/// width with the feature's letter over its columns, and of it the line's columns after the id
/// and the margin of the rows' starts (no start is shown). The ids' column is at least the
/// feature's id wide (`prepare_rows`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2945-2969
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:900-916
#[cold]
fn write_feature_line<D: super::pairwise::RowDecoration>(
    out: &mut Vec<u8>,
    rows: &RowData,
    row: usize,
    line: (i64, i64),
) {
    let Some(&Some((aln_from, aln_to))) = rows.features.get(row) else {
        return;
    };
    if !(line.0 <= aln_to && aln_from <= line.1) {
        return;
    }
    out.extend_from_slice(D::FEATURE_ID.as_bytes());
    add_space(
        out,
        (rows.max_id_len + 2 + rows.max_start_len + 2).saturating_sub(D::FEATURE_ID.len()),
    );
    out.extend((line.0..=line.1).map(|column| {
        if (aln_from..=aln_to).contains(&column) {
            D::FEATURE_CHAR
        } else {
            b' '
        }
    }));
    out.push(b'\n');
}

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1594-1627
/// (`k_IdStartMargin`, `k_StartSequenceMargin` and `k_SeqStopMargin` are 2, showalign.cpp:96-98;
/// the `size_t` sum of `maxStartLen` less `startLen`, plus 2, is at least 1.) `html`: the view's
/// `eHtml` (`View::html`), which `x_OutputSeq` reads for the row's masks only. Inlined into each
/// instance of its one caller (`display_row_data_set`), as the compiler inlines it into a caller
/// of one instance: the row lines of every program's outfmt 1 to 4 make no call.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn display_sequence_line(
    out: &mut Vec<u8>,
    rows: &RowData,
    row: usize,
    start: i64,
    end: i64,
    j: i64,
    actual_line_len: usize,
    prev_stop: i64,
    html: bool,
) {
    add_space(out, rows.max_id_len - rows.labels[row].len() + 2);
    let empty = (j > 0 && end == prev_stop) || (j == 0 && start == 1 && end == 1);
    let start_len = if empty {
        0
    } else {
        let mut buf = [0u8; 20];
        let text = crate::report::serial::asn_text::format_i64(start, &mut buf);
        out.extend_from_slice(text);
        text.len()
    };
    add_space(out, (rows.max_start_len + 2).wrapping_sub(start_len));
    output_seq(
        out,
        &rows.sequence[row],
        j as usize,
        actual_line_len,
        rows.masked[row].map(|(index, frame)| (&rows.masks[index][..], frame)),
        html,
    );
    add_space(out, 2);
    if !empty {
        let mut buf = [0u8; 20];
        out.extend_from_slice(crate::report::serial::asn_text::format_i64(end, &mut buf));
    }
    out.push(b'\n');
}

/// `x_OutputSeq` of a row line: the columns `start..start + len` of `sequence`, those of the row's
/// masks in lower case (`m_SeqLocChar` is `eLowerCase`, blast_format.cpp:1581); under `html`
/// (`eHtml`) the columns of each mask on the line in a `<font>` span (`mask_spans`,
/// `write_styled`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2486-2545
/// (The row's masks are those of its own sequence with its frame, `prepare_rows`. The
/// mismatch colours of the first branch need `eColorDifferentBases`, which no BLAST program
/// sets: blast_format.cpp, survey T4 §1.1.)
///
/// Outfmt 0 rows come without masks (their builders lowercase the letters, `HspMasks::lower_row`);
/// `-html` (T4a2) keeps the lists in a side table indexed like the hits, only under `-html`. The
/// query-anchored rows (outfmt 1 to 4) come with their masks (`prepare_rows`), under `-html` with
/// `html` (`View::html`, item T4b of line RG).
fn output_seq(
    out: &mut Vec<u8>,
    sequence: &[u8],
    start: usize,
    len: usize,
    masks: Option<(&[(i64, i64, i8)], i8)>,
    html: bool,
) {
    let end = (start + len).min(sequence.len());
    let first = out.len();
    out.extend_from_slice(&sequence[start.min(end)..end]);
    let Some((masks, row_frame)) = masks else {
        return;
    };
    lower_masked(&mut out[first..], start as i64, masks, row_frame);
    let mut spans = Vec::new();
    if html {
        for &(from, to, _) in masks.iter().filter(|&&(_, _, frame)| frame == row_frame) {
            if let Some(span) = mask_span(from, to, start as i64, len as i64) {
                spans.push(span);
            }
        }
    }
    if !spans.is_empty() {
        let letters = out.split_off(first);
        write_styled(out, &letters, start as i64, &spans);
    }
}

/// `eachSeqloc` of a mask of the columns `from..=to` on the line of columns `start..start + len`
/// (`x_OutputSeq` under `eHtml`, cited at `output_seq`): its first column on the line, and its last
/// where the mask ends on the line, else 0 (the `GetTo()` of a `CRange<int>` of 0 and 0); `None`
/// for a mask that does not meet the line and for the range `(0, 0)` that NCBI drops: a mask that
/// starts at the alignment's first column and does not end on the first line (its letters are in
/// lower case, without a span), or that covers that column alone.
fn mask_span(from: i64, to: i64, start: i64, len: i64) -> Option<(i64, i64)> {
    let lo = from.max(start);
    let hi = to.min(start + len - 1);
    if lo > hi {
        return None;
    }
    // NCBI's test that `i` equals the smaller (as `int`) of `to` and `start` plus `len`: only the
    // mask's own last column, `to`, when it lies on the line (`hi` is below `start + len`).
    let last = if to <= hi { to } else { 0 };
    (!(lo == 0 && last == 0)).then_some((lo, last))
}

/// The letters `letters` of a line of first column `start` with the spans `spans` (`mask_span`)
/// each in NCBI's mask template: a span opens at its first column and closes after its last
/// column on the line, unless that column is the line's first (`to > 0`), in which case it runs,
/// as a span that ends past the line does, to the line's end (`s_ProcessStyledContent` closes it
/// at the last letter).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2541-2573
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:374-387
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:93,111,163
/// (The letters hold no `<@`, so the template's one replacement is the letters.)
fn write_styled(out: &mut Vec<u8>, letters: &[u8], start: i64, spans: &[(i64, i64)]) {
    const OPEN: &[u8] = b"<font color=\"#000000\">";
    const CLOSE: &[u8] = b"</font>";
    let (mut front, mut end) = (false, false);
    let mut styled: Vec<u8> = Vec::new();
    for (i, &letter) in letters.iter().enumerate() {
        let i = i as i64;
        for &(from, to) in spans {
            if from - start == i {
                front = true;
            }
            if to - start == i && to - start > 0 {
                end = true;
            }
        }
        let (start_styled, stop_styled) = (front, end && front);
        let mut is_styled = false;
        if start_styled || (!styled.is_empty() && !stop_styled) {
            styled.push(letter);
            is_styled = true;
        }
        if !styled.is_empty() && (stop_styled || i == letters.len() as i64 - 1) {
            out.extend_from_slice(OPEN);
            out.append(&mut styled);
            out.extend_from_slice(CLOSE);
        }
        if !is_styled {
            out.push(letter);
        }
        if end && front {
            end = false;
            front = false;
        }
    }
}

/// One insertion of a row on a line (`SInsertInformation`): the column after which it goes
/// (`aln_start`, the anchor's columns before it less one), its first letter and its length.
#[derive(Clone, Copy)]
struct Insert {
    aln_start: i64,
    seq_start: u64,
    insert_len: u32,
}

impl Insert {
    /// The positions that `x_DoFills` reads of the insertion (its row's letters from the
    /// insertion's first letter through its last, showalign.cpp:3054): its first letter and its
    /// last.
    fn seq_range(&self) -> (u64, u64) {
        (
            self.seq_start,
            self.seq_start + u64::from(self.insert_len) - 1,
        )
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3099-3120
/// `x_GetInserts`: the insertions of row `row` (`string`, its `RowString`; `wide`, the section's)
/// that go on the line ending before the alignment's column `line_aln_stop` (the line's start
/// plus the line length), removed from the row's list, each after the column before its
/// alignment position (`SInsertInformation::aln_start`). One owner for the writer
/// (`display_inserts`) and the reads of the display (`display_reads`).
#[inline(always)]
fn line_inserts(
    string: &mut aln_vec::RowString,
    row: usize,
    line_aln_stop: i64,
    wide: &mut aln_vec::WideRows,
) -> Vec<Insert> {
    let mut insert_list = Vec::new();
    while let Some((aln, seq_start, insert_len)) =
        string.pop_insert_before(row, line_aln_stop, wide)
    {
        insert_list.push(Insert {
            aln_start: i64::from(aln.wrapping_sub(1) as i32),
            seq_start,
            insert_len,
        });
    }
    insert_list
}

/// `x_DisplayInsertsForQueryAnchored`: a line with `\` after each insertion point of the row on
/// this line, then for each round of `x_DoFills` a line of bars and a line of letters.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1629-1677
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3099-3120
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3076-3096
/// Inlined into each instance of its one caller (`display_row_data_set`), as
/// `display_sequence_line`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn display_inserts(
    out: &mut Vec<u8>,
    map: &AlnMap<'_>,
    rows: &mut RowData,
    row: usize,
    aln_start: i64,
    actual_line_len: usize,
    line_length: usize,
    sequences: &dyn Sequences,
) -> io::Result<()> {
    let insert_list = line_inserts(
        &mut rows.strings[row],
        row,
        aln_start + line_length as i64,
        &mut rows.wide,
    );
    let mut line = vec![b' '; actual_line_len];
    for insert in &insert_list {
        if let Some(byte) = column(&mut line, insert.aln_start - aln_start + 1)? {
            *byte = b'\\';
        }
    }
    let mut inserts = Vec::new();
    fill_rounds(
        actual_line_len,
        aln_start,
        insert_list,
        &mut inserts,
        |insert, new_insert| {
            let (from, to) = insert.seq_range();
            map.seq_string(row, from, to, sequences, new_insert)
                .map(|()| true)
        },
    )?;
    let base_margin = rows.max_id_len + 2 + rows.max_start_len + 2;
    for (index, insert) in inserts.iter().enumerate() {
        if index == 0 {
            add_space(out, base_margin);
            out.extend_from_slice(&line);
            out.push(b'\n');
        }
        add_space(out, base_margin);
        out.extend_from_slice(insert);
        out.push(b'\n');
    }
    Ok(())
}

/// The byte of `line` at `index` where NCBI writes the mark of an insertion (`\` or `|`); `None`
/// at `index == line.len()`, where NCBI's write changes no byte of the line.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3089 (`x_FillInserts`)
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3050 and 3060
/// (`x_DoFills`, both branches)
/// Both strings hold `aln_range.GetLength()` bytes, and `x_GetInserts` takes an insertion whose
/// alignment start is below the line's end, so the index is at most the length. It is the length
/// for an insertion after the last column of the alignment's last line: a row that ends with an
/// insertion, which the merge puts after the alignment's last column (the split row of the query's
/// own Bioseq, `aln_mix::Mix::place`, whose HSP's longest segment follows a subject insertion).
/// NCBI then writes `\` and `|` onto the strings' terminator (`operator[]` at `size()`): no byte
/// of the line changes, the lines print their spaces, and `s_AdjustInsert` puts the letters past
/// the line, right-aligned at that column. That visible result (no mark) is deterministic in NCBI
/// BLAST+ 2.17.0 (review 2 of line RG T3a: rows `db.of1.bp.lo24.f1`, `lp17.f2`, `lp58.f2`, and
/// `lp20.ll20`, where `-line_length 20` puts the insertion on no line) and LOSAT reproduces it
/// (PD-LOSAT-NCBI-DEFECTS rule 2). An index past the length, which `x_GetInserts` cannot give, is
/// LOSAT's internal error.
fn column(line: &mut [u8], index: i64) -> io::Result<Option<&mut u8>> {
    let len = line.len();
    match usize::try_from(index) {
        Ok(index) if index == len => Ok(None),
        Ok(index) if index < len => Ok(Some(&mut line[index])),
        _ => Err(internal("an insertion outside its line")),
    }
}

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3031-3073
/// `x_DoFills` (the recursion as a loop): the bar and letter lines of the insertions
/// `insert_list` of one row on the line of `aln_range_len` columns from `aln_start`, added to
/// `inserts`, each insertion read (`GetSeqString`, showalign.cpp:3054) by `read(insert,
/// new_insert)` into the emptied `new_insert` where the round places it, in NCBI's order: a
/// read's letters place the next insertion of the round (`adjust_insert`), so the order of the
/// reads depends on their lengths. `read`'s `false` (the read throws, the model of the display's
/// reads, `display_reads`) stops the rounds: `false`. One owner of the order of the insertions'
/// reads for the writer (`display_inserts`: the row's letters, which are not masked: the row's
/// `GetSeqString`, reverse-complemented on a minus-strand row, translated on a row of width 3,
/// whose insertion's length is in nucleotides) and `display_reads`. Inlined into each caller
/// (`display_inserts`, and thus into each instance of `display_row_data_set`, as the compiler's
/// single-instance inlining did).
#[inline(always)]
fn fill_rounds<E: From<io::Error>>(
    aln_range_len: usize,
    aln_start: i64,
    mut insert_list: Vec<Insert>,
    inserts: &mut Vec<Vec<u8>>,
    mut read: impl FnMut(&Insert, &mut Vec<u8>) -> Result<bool, E>,
) -> Result<bool, E> {
    let mut new_insert = Vec::new();
    while !insert_list.is_empty() {
        let mut bar = vec![b' '; aln_range_len];
        let mut seq = Vec::new();
        let mut left_over = Vec::new();
        let mut is_first_insert = true;
        let mut prvs_insert_aln_end = 0i64;
        for insert in insert_list {
            let cur_insert_aln_start = insert.aln_start;
            if let Some(byte) = column(&mut bar, cur_insert_aln_start - aln_start + 1)? {
                *byte = b'|';
            }
            if is_first_insert || cur_insert_aln_start - prvs_insert_aln_end >= 1 {
                new_insert.clear();
                if !read(&insert, &mut new_insert)? {
                    return Ok(false);
                }
                prvs_insert_aln_end =
                    adjust_insert(&mut seq, &new_insert, cur_insert_aln_start, aln_start);
                is_first_insert = false;
            } else {
                prvs_insert_aln_end += add_bar(&mut seq, cur_insert_aln_start, aln_start);
                left_over.push(insert);
            }
        }
        inserts.push(bar);
        inserts.push(seq);
        insert_list = left_over;
    }
    Ok(true)
}

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2980-2992
fn add_bar(seq: &mut Vec<u8>, insert_alnpos: i64, aln_start: i64) -> i64 {
    let end = seq.len() as i64 - 1;
    let bar_pos = insert_alnpos - aln_start + 1;
    if bar_pos - end > 1 {
        add_space(seq, (bar_pos - end - 1) as usize);
        seq.push(b'|');
    } else if bar_pos - end == 1 {
        seq.push(b'|');
    }
    (bar_pos - end).max(0)
}

/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:3003-3029
fn adjust_insert(
    cur_insert: &mut Vec<u8>,
    new_insert: &[u8],
    insert_alnpos: i64,
    aln_start: i64,
) -> i64 {
    let cur_insert_size = cur_insert.len() as i64;
    let insert_left_space = insert_alnpos - aln_start - cur_insert_size + 2;
    let new_insert_size = new_insert.len() as i64;
    if insert_left_space - new_insert_size >= 1 {
        add_space(cur_insert, (insert_left_space - new_insert_size) as usize);
        cur_insert.extend_from_slice(new_insert);
    } else {
        if cur_insert_size > 0 {
            cur_insert.push(b' ');
        }
        cur_insert.extend_from_slice(new_insert);
    }
    aln_start + cur_insert.len() as i64 - 1
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests_hr2dl;
#[cfg(test)]
mod tests_insreads;
#[cfg(test)]
mod tests_kb12h;
#[cfg(test)]
mod tests_patcol;
#[cfg(test)]
mod tests_ps15b2;
#[cfg(test)]
mod tests_recorded;
#[cfg(test)]
mod tests_t3b;
#[cfg(test)]
mod tests_t3c;
#[cfg(test)]
mod tests_t3c_self;
#[cfg(test)]
mod tests_t4a0;
#[cfg(test)]
mod tests_t4a1;
#[cfg(test)]
mod tests_x2g;
