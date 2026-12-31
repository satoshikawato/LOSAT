//! The report records of the serialized formats (outfmt 8, 9, 12): per query, borrowed
//! views of a program's final hit lists in NCBI's terms, built only when such a format is
//! requested (`ReportNeeds::seqalign`), into buffers reused from query to query, and dropped
//! after the query's document is written. Nothing here flows through the search's pools,
//! pipes or heaps; each program's adapter (`algorithm/<program>/seqalign.rs`) builds them
//! from its own HSPs.
//!
//! The fields are those of NCBI's `BlastHSP` that the Seq-align conversion reads.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:126-148
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:96-101

use crate::blastinput::app::{Program, ReportFormat};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::Placements;
use crate::common::GapEditOp;
use crate::core::subject_pos::SubjectPos;

use super::seqid::SeqId;

/// What the requested formats of a search need from its reports beyond outfmt 0, 6 and 7,
/// decided once per search where the program reads its formats; the search itself never
/// reads it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ReportNeeds {
    /// A Seq-annot of Seq-aligns is written (outfmt 8, 9, 12): the reports build
    /// `HspRecord`s, and a database's name and title are checked
    /// (`report::serial::seqalign::check_database`).
    pub seqalign: bool,
}

impl ReportNeeds {
    /// The needs of the requested formats.
    pub fn of(formats: impl IntoIterator<Item = ReportFormat>) -> Self {
        let mut needs = Self::default();
        for format in formats {
            needs.seqalign |= crate::report::serial::SerialFormat::of(format).is_some();
        }
        needs
    }
}

/// Overrides on a translated gapped Std-seg Seq-align produced when `-subject`'s Seq-loc mapper
/// truncates a TBLASTN `-in_pssm -window_size 0` alignment that started on its frame's NULLB.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1538-1565,3083-3094
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StdSegNullb {
    /// `x_InvalidateScores`: omit the `score` member of the `Seq-align`.
    pub omit_scores: bool,
    /// Last Std-seg override `(subject_fuzz_to_in_searched_coords, query_to_decrement)`:
    /// writes an alternative `fuzz-to` at `subject_fuzz_to` shifted by the subject offset on the
    /// last subject interval and subtracts `query_to_decrement` (1, `true`, when the trailing
    /// substitution has at least two residues; 0, `false`, when it has one) from the last query
    /// interval's `to`. A `bool`, as the decrement is only ever 0 or 1, which keeps the pair at 8
    /// bytes and `HspRecord` at 96 (`core/subject_pos_tests.rs`).
    pub last_seg_fuzz: Option<(u32, bool)>,
}

/// One HSP of a query's final hit list, as NCBI's `BlastHSP` holds it when the Seq-aligns
/// are made (`BlastHitList2SeqAlign_OMF`).
#[derive(Clone, Copy, Debug)]
pub struct HspRecord<'a> {
    /// The index of the HSP's subject in the query's `SubjectRecord`s. The HSPs of one
    /// subject are consecutive, in NCBI's Seq-align order.
    pub subject: u32,
    /// `query.offset` and `query.end` (exclusive): positions in the HSP's query context
    /// (the reverse complement for a minus-strand BLASTN HSP; the frame's protein for a
    /// translated query), in the searched letters.
    pub q_offset: i32,
    pub q_end: i32,
    /// The query letters that `-subject`'s Seq-loc mapper left out of the HSP (the records of
    /// BLASTX and TBLASTN come mapped, `serial::seqalign::mapped_script`: an end `Ins`), which its
    /// `hsp_percent_coverage` still counts (`MappedScript::query_left_out`); 0 for every other HSP.
    pub q_left_out: i32,
    /// `subject.offset` and `subject.end` (exclusive), likewise for the subject: full-subject
    /// positions ([`SubjectPos`], NCBI's `Int4` widened for subjects of 2^31 letters or more).
    pub s_offset: SubjectPos,
    pub s_end: SubjectPos,
    /// `query.frame` and `subject.frame`: 0 for a protein, +1/-1 for a nucleotide strand,
    /// +-1..3 for a translation frame.
    pub q_frame: i8,
    pub s_frame: i8,
    /// `score` (the raw score).
    pub score: i32,
    /// `num`: the size of the HSP's linked set (0 or 1 when it is not linked).
    pub num: i32,
    /// `evalue` (the sum e-value of a linked set) and `bit_score`.
    pub evalue: f64,
    pub bit_score: f64,
    /// `num_ident` and `num_positives`: the engine's counts (not a display recount).
    pub num_ident: i32,
    pub num_positives: i32,
    /// `comp_adjustment_method`: 0, 1 or 2.
    pub comp_adjust: u8,
    /// `gap_info`: the edit script, in the context's direction. An empty script stands
    /// for one substitution over the query's extent.
    pub ops: &'a [GapEditOp],
    /// Optional `-subject` mapper override for TBLASTN NULLB-start alignments (`None` for all
    /// ordinary HSPs).
    pub std_seg_nullb: Option<StdSegNullb>,
}

/// A query of the search, as the Seq-aligns name and measure it.
#[derive(Clone, Copy, Debug)]
pub struct QueryRecord<'a> {
    /// `local str "Query_N"`, N = the record's position in the input.
    pub id: SeqId<'a>,
    /// The length of the searched letters (with `-query_loc`, of the interval;
    /// `query_data.GetSeqLength`).
    pub searched_length: i32,
    /// The start of the `-query_loc` interval in the record (0 without one), which
    /// `RemapToQueryLoc` adds to the query row.
    pub offset: i32,
}

impl HspRecord<'_> {
    /// Whether the HSP's Std-seg rows are empty (an ungapped HSP of length 0,
    /// `serial::seqalign::ungapped_rows_empty`).
    pub fn rows_empty(&self) -> bool {
        super::serial::seqalign::ungapped_rows_empty(
            i64::from(self.q_offset),
            i64::from(self.q_end),
        )
    }
}

/// A subject with HSPs, as the Seq-aligns name and measure it.
#[derive(Clone, Copy, Debug)]
pub struct SubjectRecord<'a> {
    /// `local str "Subject_N"` (`-subject`) or `general { db "BL_ORD_ID", tag id <oid> }`
    /// (`-db`).
    pub id: SeqId<'a>,
    /// The length of the searched letters (with `-subject_loc`, of the interval; [`SubjectPos`]).
    pub searched_length: SubjectPos,
    /// The start of the `-subject_loc` interval in the record (0 without one, and always 0
    /// for `-db`), which `s_RemapToSubjectLoc` adds to the subject row.
    pub offset: SubjectPos,
    /// The strings of the Seq-aligns' `use_this_seqid` (`ParsedSubject::use_this_seqid`), empty
    /// ([`NO_USE_THIS_SEQID`]) when they have none: every search but a `-db` search with a
    /// positive list. A reference to the owner's `Vec` (8 bytes, not a slice's 16), which keeps the
    /// record at 48 bytes with its 64-bit `searched_length` and `offset`
    /// (`core/subject_pos_tests.rs`).
    pub use_this_seqid: &'a Vec<Vec<u8>>,
}

/// The `use_this_seqid` of a subject without strings (`SubjectRecord::use_this_seqid`).
pub static NO_USE_THIS_SEQID: Vec<Vec<u8>> = Vec::new();

/// What a whole search contributes to every document.
#[derive(Clone, Copy, Debug)]
pub struct RunRecord<'a> {
    /// The program, which names the "Blast Type" and selects the segment form.
    pub program: Program,
    /// The database title (`-db`), or `None` for a `-subject` search.
    pub db_title: Option<&'a [u8]>,
    /// Whether the search is gapped (`BLASTHspListToSeqAlign`) or ungapped
    /// (`BLASTUngappedHspListToSeqAlign`).
    pub gapped: bool,
    /// The program type of a search that `program` does not name (`ProgramType`; `None`:
    /// `program`'s): the Seq-annots' "Blast Type", and psiblast's rule for a `num_ident` of 0.
    pub program_type: Option<ProgramType>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:666-673
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:676-694
/// The program type (`EBlastProgramType`) of a search that its `Program` does not name, which
/// the formatter's program name is (`Blast_ProgramNameFromType`): the Seq-annots' "Blast Type"
/// (outfmt 8, 9, 12) is `ProgramNameToEnum` of it. A PSSM search's options are their own
/// (psiblast's, also of a FASTA query's first round, and PSI-TBLASTN's of tblastn `-in_pssm`), and
/// so are an RPS search's, whose subjects are the profiles of an RPS database (rpsblast of
/// BLASTP, rpstblastn of BLASTX). The archive's Seq-aligns carry no Blast Type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProgramType {
    /// `psiblast`, `ePSIBlast`.
    PsiBlast,
    /// `psitblastn`, `ePSITblastn`.
    PsiTblastn,
    /// `rpsblast`, `eRPSBlast`.
    RpsBlast,
    /// `rpstblastn`, `eRPSTblastn`.
    RpsTblastn,
    /// `deltablast`, `eDeltaBlast`.
    DeltaBlast,
}

impl ProgramType {
    /// The program's name (`Blast_ProgramNameFromType`, the one spelling of each): the Seq-annots'
    /// "Blast Type" and BLAST XML's `BlastOutput_program`.
    pub fn name(self) -> &'static str {
        match self {
            ProgramType::PsiBlast => "psiblast",
            ProgramType::PsiTblastn => "psitblastn",
            ProgramType::RpsBlast => "rpsblast",
            ProgramType::RpsTblastn => "rpstblastn",
            ProgramType::DeltaBlast => "deltablast",
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:861-871
    /// Whether a search of the program is an iterative one (`IsIterativeSearch`, the formatter's
    /// `m_IsIterative`): psiblast, PSI-TBLASTN (tblastn `-in_pssm`) and DELTA-BLAST. The one owner
    /// of this fact for every report: the XML2 and JSON documents of such a search are held
    /// (`blast_xml2::reports_held`) and list a database search's results as its rounds.
    pub fn is_iterative(self) -> bool {
        matches!(
            self,
            ProgramType::PsiBlast | ProgramType::PsiTblastn | ProgramType::DeltaBlast
        )
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:293-294
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:120-168
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-172
/// Whether the results of a search of `program_type` (`RunRecord::program_type`; `None`: its
/// `Program`'s own) carry the query's masks, the SEG intervals and `-lcase_masking` runs that the
/// reports show (outfmt 0's lower case, BLAST XML's masked letters, the archive's masks):
/// `CLocalBlast::Run` sets them on its results (BLASTP, RPS-BLAST and the others), while
/// `CPsiBlastImpl::Run` returns the traceback's results without them (psiblast in every round,
/// also a FASTA query's first, deltablast in every round, and PSI-TBLASTN of tblastn `-in_pssm`).
/// The one owner of this rule for every report of these searches.
pub fn carries_query_masks(program_type: Option<ProgramType>) -> bool {
    !matches!(
        program_type,
        Some(ProgramType::PsiBlast | ProgramType::PsiTblastn | ProgramType::DeltaBlast)
    )
}

impl RunRecord<'_> {
    /// Whether the Seq-aligns are remapped to their subjects' locations: a `-subject` search,
    /// whose sequence source can return partial sequences (a database's cannot).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1645
    pub fn remaps_subjects(&self) -> bool {
        self.db_title.is_none()
    }
}

/// How a program's reports name its subjects: the records of a `-subject` set
/// (`Subject_N`), or the ordinal IDs of a database's reported sequences by the rank that
/// the final hit lists use, with the database's title (NCBI's `m_DbInfo.front().definition`).
#[derive(Clone, Copy)]
pub enum SubjectNames<'a> {
    Records(&'a [FastaRecord]),
    /// The records of a protein `-subject` set, whose letters lie beside them.
    Coded(crate::blastinput::coded_subjects::FastaSubjects<'a>),
    Database {
        ordinals: &'a [u32],
        /// The OID of each ordinal id, which names a sequence without parsed Seq-ids.
        oids: crate::seqdb::OidMap<'a>,
        title: &'a [u8],
        /// The subjects with parsed Seq-ids by rank (empty without them): their Seq-align id
        /// (`report::db_subject::ParsedSubject::alignment_id`).
        parsed: &'a [Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>],
    },
}

impl<'a> SubjectNames<'a> {
    /// The records of a `-subject` set; none for a database.
    pub(crate) fn records(&self) -> &'a [FastaRecord] {
        match *self {
            SubjectNames::Records(records) => records,
            SubjectNames::Coded(subjects) => subjects.records(),
            SubjectNames::Database { .. } => &[],
        }
    }

    /// The database title of `RunRecord::db_title`.
    pub fn db_title(&self) -> Option<&'a [u8]> {
        match *self {
            SubjectNames::Records(_) | SubjectNames::Coded(_) => None,
            SubjectNames::Database { title, .. } => Some(title),
        }
    }

    /// The record of subject `index` (by rank for a database): its Seq-id, the searched
    /// length and the `-subject_loc` start `offset`. A database's sequences are searched
    /// whole and have no subject remap (`CanReturnPartialSequence` is false for CSeqDB,
    /// blast_seqalign.cpp:1630-1645); their length is `database_length` (the caller's, where
    /// a row reads it).
    pub fn record(
        &self,
        index: usize,
        offset: usize,
        database_length: SubjectPos,
    ) -> SubjectRecord<'a> {
        match *self {
            SubjectNames::Coded(subjects) => SubjectRecord {
                id: self.seq_id(index),
                searched_length: subjects.length(index) as SubjectPos,
                offset: offset as SubjectPos,
                use_this_seqid: &NO_USE_THIS_SEQID,
            },
            SubjectNames::Records(records) => SubjectRecord {
                id: self.seq_id(index),
                searched_length: records[index].seq().len() as SubjectPos,
                offset: offset as SubjectPos,
                use_this_seqid: &NO_USE_THIS_SEQID,
            },
            SubjectNames::Database { parsed, .. } => SubjectRecord {
                id: self.seq_id(index),
                searched_length: database_length,
                offset: 0,
                use_this_seqid: crate::report::db_subject::use_this_seqid(
                    parsed.get(index).and_then(Option::as_deref),
                ),
            },
        }
    }

    /// The Seq-align id of subject `index` (by rank for a database): a record's
    /// (`FastaRecord::seq_id`), a database sequence's (`query_anchored::database_seq_id`).
    pub(crate) fn seq_id(&self, index: usize) -> SeqId<'a> {
        match *self {
            SubjectNames::Records(records) => records[index].seq_id(),
            SubjectNames::Coded(subjects) => subjects.records()[index].seq_id(),
            SubjectNames::Database {
                ordinals,
                oids,
                parsed,
                ..
            } => crate::report::query_anchored::database_seq_id(
                parsed.get(index).and_then(Option::as_deref),
                oids.oid(ordinals[index]),
            ),
        }
    }
}

/// The queries of a program's reports: the searched records (with their local IDs
/// `Query_N`), their searched lengths, and where each lies in its record (`-query_loc`).
pub struct QueryNames<'a> {
    pub records: &'a [FastaRecord],
    pub searched_lengths: &'a [usize],
    pub placements: &'a Placements,
}

impl<'a> QueryNames<'a> {
    /// The record of query `index`.
    pub fn record(&self, index: usize) -> QueryRecord<'a> {
        QueryRecord {
            id: self.records[index].seq_id(),
            searched_length: self.searched_lengths[index] as i32,
            offset: self.placements.offset(index) as i32,
        }
    }
}
