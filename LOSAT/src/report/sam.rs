//! SAM (outfmt 17) of the Seq-aligns of a nucleotide search: NCBI's `CBlast_SAM_Formatter`
//! (`CSAM_Formatter`, `CSAM_CIGAR_Formatter`, `CCIGAR_Formatter`), which keeps every record until
//! the formatter is destroyed and writes the header last. One [`SamDocument`] holds a run's
//! records as rendered bytes, its `@SQ` lines and the references it has listed; [`SamDocument::finish`]
//! writes the document.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:313-316,405-441, :405-442
//!
//! The record of a Seq-align is the one NCBI's `CSAM_CIGAR_Formatter::AddRow` makes from its
//! Dense-seg (`CCIGAR_Formatter::x_FormatLine` for the CIGAR). A gapped search has a Seq-align per
//! HSP, whose Dense-seg is the one that outfmt 8 and 12 write
//! (`report::serial::seqalign::gapped_segments`); an ungapped search has a Seq-align per subject,
//! whose Dense-diags (one per HSP) the formatter joins into one Dense-seg
//! (`report::serial::seqalign::ungapped_segments`), so a subject has one record. A translated
//! ungapped search (TBLASTX's strategy run by BLASTN's application) has a Seq-align of Std-segs per
//! subject, which the formatter converts into one Dense-seg (`translated_segments`): a subject whose
//! Std-segs change a row's strand has no record (the conversion throws; `SamDocument::query` counts
//! it), and a record has no score tags (the Seq-align holds no scores).

use crate::core::subject_pos::SubjectPos;
use std::collections::HashSet;
use std::io::{self, Write};

use anyhow::Result;

use super::record::{HspRecord, QueryRecord, RunRecord, SubjectRecord};
use super::seqid::SeqId;
use super::serial::seqalign::{
    gapped_segments, seq_align_hsps, seqalign_evalue, translated_segments, ungapped_segments,
    untranslated, Segments, Strand, GAP_VALUE,
};
use super::serial::seqalign_read::PairDenseg;
use crate::seqid::relation::HandleSet;

/// The words of the custom specification of outfmt 17 that NCBI reads.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:84-104
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct SamSpec {
    /// `SR`: the subject is the reference and the query the target (`m_refRow` 0).
    pub subject_as_reference: bool,
    /// `SQ`: the target's letters are written in SEQ (`fSAM_SeqData`).
    pub sequence: bool,
}

impl SamSpec {
    /// The words of `spec` (split at every space; exactly `SQ` and `SR` count, anything else
    /// is ignored).
    pub fn parse(spec: impl AsRef<[u8]>) -> Self {
        let mut parsed = Self::default();
        for word in spec.as_ref().split(|&byte| byte == b' ') {
            match word {
                b"SR" => parsed.subject_as_reference = true,
                b"SQ" => parsed.sequence = true,
                _ => {}
            }
        }
        parsed
    }
}

/// The Seq-id that SAM names a FASTA record (a query, or a `-subject` record) by: the local id, or
/// with `-parse_deflines` the id of the record's Bioseq that `AdjustSeqIdType` with
/// `eGetId_ForceAcc` finds (`db_subject::forced_accession`).
///
/// The Seq-id is the one of the alignment's own Seq-loc (`FastaRecord::seq_loc_believed`): a
/// repeated query is named by its own record's id, not the earlier record's that the scope finds
/// (line RG-XT item X7-2c, R7a defect A).
///
/// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-132, :133-142
pub fn fasta_sam_id(record: &crate::blastinput::fasta_reader::FastaRecord) -> SeqId<'_> {
    match record.seq_loc_believed() {
        Some(ids) => SeqId::Db(crate::report::db_subject::forced_accession(
            &ids.best, &ids.ids,
        )),
        None => SeqId::Local(&record.local_id),
    }
}

/// The Seq-id that SAM names the `-subject` record `record` (subject index `s_idx`) by, and the
/// key of the reference that it is: its own (`fasta_sam_id`, `SamKey::Own` of its index), or,
/// where the scope finds a query's Bioseq `found` for its Seq-align id (`report::query_bioseq::
/// FoundShown` by the subject index, line RG-XT item X7-6), the Seq-id that `GetAccVer` gives from
/// that Seq-align id and the found Bioseq's ids, listed by that Bioseq (`SamKey::Found`), as
/// [`database_reference`] names a database sequence; `own_number` is the index where that Seq-id
/// is the record's own SAM id.
/// Only a record read with `-parse_deflines` is found as a query. Its ids are shown
/// (`seq_loc_believed`), a generated `lcl|Subject_N` too (`>` with no id): such a record found as
/// the query of that id is the found Bioseq's reference, named by its own id (`own_number` its
/// index).
///
/// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-132, :179-187, :445-452
pub fn record_reference<'a>(
    record: &'a crate::blastinput::fasta_reader::FastaRecord,
    found: Option<&'a crate::report::shown_bioseq::FoundBioseq>,
    s_idx: usize,
) -> (SeqId<'a>, SamKey<'a>) {
    let number = s_idx as u64;
    match (record.seq_loc_believed(), found) {
        (Some(ids), Some(found)) => {
            let id = crate::report::db_subject::forced_accession(
                &ids.best,
                &found.record.bioseq_defline().ids,
            );
            let own = crate::report::db_subject::forced_accession(&ids.best, &ids.ids);
            let own_number = (std::ptr::eq(id, own) || id == own).then_some(number);
            let bioseq = std::ptr::from_ref(found) as usize;
            (SeqId::Db(id), SamKey::Found { bioseq, own_number })
        }
        _ => (fasta_sam_id(record), SamKey::Own(number)),
    }
}

/// The Seq-id that SAM names a database sequence by, and the key of the reference that it is
/// (`SamKey`): an id of its Bioseq where it has parsed Seq-ids (`ParsedSubject::sam_id`), else its
/// `BL_ORD_ID` (the OID of `ordinal`); the sequence's own reference, keyed by `ordinal`. Where
/// the scope finds a query's Bioseq `found` for its Seq-align id (`report::query_bioseq::FoundShown`,
/// by the query's own, weak or generated id: line RG item X7-2b, decision XT-X7-2b-10),
/// `GetAccVer` still answers the Seq-align id itself where that is an accession with a version,
/// else reads the found Bioseq's ids, else keeps the Seq-align id
/// (`ParsedSubject::sam_id_found_as`): never the found record's own Seq-align id. That reference is
/// the found Bioseq, listed under that Seq-id's `CSeq_id_Handle` in the single run-wide handle
/// set (`SamKey::Found`, decision XT-X7-2b-15). Where the scope finds no query's Bioseq and gets
/// none of the sequence's own for its Seq-align id (`ParsedSubject::empty_handle`, line DBID item
/// pdbblank), the reference is that empty handle (`SamKey::Empty`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-132, :179-187, :445-452
/// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2735-2763
pub fn database_reference<'a>(
    subject: Option<&'a crate::report::db_subject::ParsedSubject>,
    found: Option<&'a crate::report::shown_bioseq::FoundBioseq>,
    oids: crate::seqdb::OidMap<'_>,
    ordinal: u32,
) -> (SeqId<'a>, SamKey<'a>) {
    let number = u64::from(ordinal);
    match (subject, found) {
        (Some(subject), Some(found)) => {
            let id = subject.sam_id_found_as(&found.record);
            let own = subject.sam_id();
            let own_number = (std::ptr::eq(id, own) || id == own).then_some(number);
            let bioseq = std::ptr::from_ref(found) as usize;
            (SeqId::Db(id), SamKey::Found { bioseq, own_number })
        }
        (Some(subject), None) => {
            let key = if subject.empty_handle() {
                SamKey::Empty(EmptyHandle {
                    subject,
                    oid: Some(oids.oid(ordinal)),
                })
            } else {
                SamKey::Own(number)
            };
            (SeqId::Db(subject.sam_id()), key)
        }
        // Only a sequence with parsed Seq-ids is found as a query (`FoundShown::note` and
        // `note_generated_find` read its `ParsedSubject`).
        (None, _) => (SeqId::BlOrdId(oids.oid(ordinal)), SamKey::Own(number)),
    }
}

/// What tells two references of a document apart (`CSAM_CIGAR_Formatter::AddRow`'s set of the
/// Bioseqs of a call, then `CSAM_Formatter`'s list of the handles of the run's references: a
/// reference is listed in `@SQ` where its Bioseq is new in the call and its Seq-id's handle new in
/// the run).
///
/// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, :445-452
#[derive(Clone, Copy, Debug)]
pub enum SamKey<'a> {
    /// A sequence whose Bioseq and handle are its own: a query by its number in the run, a
    /// database sequence by its ordinal id, a `-subject` record by its index.
    Own(u64),
    /// A database sequence or a `-subject` record whose Seq-align id the scope finds a query's
    /// Bioseq for: that Bioseq (the address of its `FoundBioseq`, one per found query and batch)
    /// and, where the Seq-id SAM writes for it is the sequence's own SAM id, its ordinal id or
    /// subject index (`own_number`, fallback only when the parsed Seq-id has no handle key of its
    /// own).
    Found {
        bioseq: usize,
        own_number: Option<u64>,
    },
    /// A database sequence, or an archive's Seq-align id that no Bioseq holds, whose Bioseq
    /// handle NCBI's formatter gets empty for its Seq-align id ([`EmptyHandle`]): no Bioseq of
    /// its own, so never listed in `@SQ`. The variant fits beside
    /// `Found`'s niche: a key keeps dev's 24 bytes and a [`SamSequence`] dev's size (88 on 64-bit
    /// targets).
    Empty(EmptyHandle<'a>),
}

/// The references that a document has listed in `@SQ` ([`SamKey`]):
/// - `numbers`: sequence keys (`SamKey::Own`, and the fallback for generated local / ordinal ids
///   or parsed ids without a handle key of their own);
/// - `seen_handles`: the `CSeq_id_Handle`s of parsed reference Seq-ids (`SeqId::Db`) already
///   listed in `@SQ` (`CSAM_Headers::AddSequence`), shared by own and found references alike, two
///   handles one only where NCBI's are (`relation::HandleSet` compares their bytes, not a hash of
///   them; line RG-XT item X7-2k); empty when references have only generated local or ordinal ids;
/// - `call_bioseqs`: the found Bioseqs already listed in the current query call
///   (`CSAM_CIGAR_Formatter::AddRow`'s `m_KnownRefSeqs`).
#[derive(Default)]
struct Listed {
    numbers: HashSet<u64>,
    seen_handles: HandleSet,
    call_bioseqs: Vec<usize>,
}

impl Listed {
    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, :445-452
    // `AddRow` lists a reference whose Bioseq its call has not listed (`m_KnownRefSeqs`) and
    // whose `CSeq_id_Handle` the run has not (`CSAM_Headers::AddSequence`). Both own and found
    // references read and write `seen_handles` for parsed Seq-ids (`SeqId::Db`). Generated local
    // ids (`Query_N`, `Subject_N`) and database ordinal ids (`BL_ORD_ID`) are already distinct
    // per `number`. When `HandleSet::insert` returns `None` (`with_handle_key`):
    // - `Ok(None)` (`Textseq-id` with neither accession nor name): NCBI's `CSeq_id_Textseq_Tree`
    //   allocates a fresh `CSeq_id_Handle` on every call (`seq_id_tree.cpp:1187-1198`), so
    //   references with distinct numbers never deduplicate;
    // - `Err(TreeHandle::Giim)` (`giim` id, `seq_id_tree.cpp:2926-2941`): its handle depends on
    //   process-wide `GiimTree` state and falls back to `numbers` (or is listed for a found
    //   reference whose Seq-id is not the subject's own).
    /// Whether `reference` is new: listed now. `Err`: its Bioseq handle is empty (`SamKey::Empty`),
    /// whose length the `@SQ` line reads (NCBI's null pointer exception, before the handle is kept
    /// as known: every listing of it throws), with nothing listed.
    fn first<'r>(
        &mut self,
        reference: &SamSequence<'r>,
        subject_as_reference: bool,
    ) -> Result<bool, EmptyHandle<'r>> {
        match reference.key {
            SamKey::Own(number) => Ok(self.first_own(reference, number, subject_as_reference)),
            SamKey::Empty(empty) => Err(empty),
            SamKey::Found { bioseq, own_number } => {
                if self.call_bioseqs.contains(&bioseq) {
                    return Ok(false);
                }
                self.call_bioseqs.push(bioseq);
                Ok(match reference.record.id() {
                    SeqId::Db(parsed) => match self.seen_handles.insert(parsed) {
                        Some(new) => new,
                        None => own_number.is_none_or(|number| self.numbers.insert(number)),
                    },
                    SeqId::Local(_) | SeqId::BlOrdId(_) => {
                        own_number.is_none_or(|number| self.numbers.insert(number))
                    }
                })
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:445-452
    // `CSAM_Headers::AddSequence` skips a reference whose `CSeq_id_Handle` is already listed
    // across the whole run (for example two query records with one parsed Seq-id in one batch
    // or across batches). Generated local ids (`Query_N`, `Subject_N`) and database ordinal
    // ids (`BL_ORD_ID`) are already distinct per `number`. When `HandleSet::insert` returns `None`
    // (`Ok(None)` empty `Textseq-id` or `Err(TreeHandle::Giim)` `giim`), non-`SR` mode falls back
    // to `numbers` (`SR` mode already checked `numbers` above).
    fn first_own(
        &mut self,
        reference: &SamSequence<'_>,
        number: u64,
        subject_as_reference: bool,
    ) -> bool {
        match reference.record.id() {
            SeqId::Db(parsed) => {
                if subject_as_reference && !self.numbers.insert(number) {
                    return false;
                }
                match self.seen_handles.insert(parsed) {
                    Some(new) => new,
                    None => subject_as_reference || self.numbers.insert(number),
                }
            }
            SeqId::Local(_) | SeqId::BlOrdId(_) => self.numbers.insert(number),
        }
    }

    fn clear(&mut self) {
        self.numbers.clear();
        self.seen_handles.clear();
        self.call_bioseqs.clear();
    }
}

/// A sequence that a record names: the query, or a subject.
#[derive(Clone, Copy, Debug)]
pub struct SamSequence<'a> {
    /// The Seq-id and the searched length (`QueryRecord`, `SubjectRecord`) that the Dense-seg
    /// is made from.
    pub record: SamId<'a>,
    /// What tells the references listed in `@SQ` apart, in every call of a run.
    pub key: SamKey<'a>,
    /// The sequence's index for [`SamLetters`].
    pub index: usize,
    /// The length of the whole Bioseq (`GetBioseqLength`, also where a range was searched;
    /// [`SubjectPos`]: NCBI's `TSeqPos`, widened for subjects of 2^32 letters or more).
    pub length: SubjectPos,
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-235
/// A subject whose Bioseq handle is empty (`ParsedSubject::empty_handle`, line DBID item
/// pdbblank; `blast_formatter`'s `SubjectSource::NoBioseq`), the key of its reference
/// (`SamKey::Empty`, made by [`database_reference`] and by `sam_archive`'s `Slots`): as the
/// target, `AddRow` writes no clip after its range (it reads no `GetBioseqLength`) and, with `SQ`,
/// an `N` for each letter of its range; as the reference (`SR`), NCBI stops with a null pointer
/// exception where `AddRow` lists it in `@SQ` (`refseq.GetBioseqLength()` of the empty handle),
/// which LOSAT refuses after the records before it ([`SamDocument::query`],
/// [`SamDocument::query_aligns`]).
#[derive(Clone, Copy, Debug)]
pub struct EmptyHandle<'a> {
    /// The subject's parsed Seq-ids.
    pub subject: &'a crate::report::db_subject::ParsedSubject,
    /// Its OID, for LOSAT's refusal; `None`: no database sequence.
    pub oid: Option<crate::seqdb::Oid>,
}

impl EmptyHandle<'_> {
    /// LOSAT's refusal where the records name this subject as a reference (`SR`), from `program`.
    fn reference_refusal(self, program: &str) -> anyhow::Error {
        let describe = match self.oid {
            Some(oid) => crate::report::tabular::failed_database_subject(
                oid,
                None,
                Some(self.subject),
                false,
            ),
            None => format!(
                "subject Seq-id {}, by which NCBI BLAST+'s scope gets no Bioseq",
                String::from_utf8_lossy(&self.subject.alignment_fasta())
            ),
        };
        crate::report::tabular::row_stop_refusal(
            crate::report::tabular::RowStop {
                subject: 0,
                kind: crate::report::tabular::RowStopKind::Refused(
                    crate::report::tabular::RowRefusal::EmptyHandleReference,
                ),
                lineless: false,
            },
            describe,
            program,
        )
    }
}

/// The Seq-id, searched length and range start of a query or a subject.
#[derive(Clone, Copy, Debug)]
pub enum SamId<'a> {
    Query(QueryRecord<'a>),
    Subject(SubjectRecord<'a>),
}

impl SamId<'_> {
    fn id(&self) -> SeqId<'_> {
        match self {
            SamId::Query(query) => query.id,
            SamId::Subject(subject) => subject.id,
        }
    }

    fn name(&self, out: &mut Vec<u8>) {
        match self {
            SamId::Query(query) => query.id.sam_name(out),
            SamId::Subject(subject) => subject.id.sam_name(out),
        }
    }
}

/// Which row's sequence the letters are of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SamRow {
    Query,
    Subject,
}

/// The letters of the Bioseqs for SEQ.
pub trait SamLetters {
    /// Appends the letters `[from, to)` (record coordinates) of query or subject `index` to
    /// `out`, in upper case IUPAC.
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()>;

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-142, 179-211
    /// The exception of the subject `index` where the scope's `GetBioseqHandle` of it throws (a
    /// lookup in the database that throws on the id), which ends the query at the first record
    /// of that subject (`SamDocument::query_aligns`): `None` for every subject that loads, and
    /// for every search, whose subjects are read already.
    fn handle_throws(&mut self, _index: usize) -> Option<anyhow::Error> {
        None
    }
}

/// What BLASTN's SAM (`blastn::sam::add_blastn_sam`) and TBLASTX's
/// (`tblastx::sam::write_tblastx_sam`) read of the scope's finds (line RG item X7-2b).
pub(crate) struct SamFinds<'a, 's> {
    /// The query Bioseq that NCBI's scope finds for a reported database sequence or `-subject`
    /// record, by the call's query and the subject's index (`report::query_bioseq::FoundFrom::of`
    /// of the ordinal id, or of the subject index: `record_reference`).
    pub of: &'a dyn Fn(usize, usize) -> Option<&'s crate::report::shown_bioseq::FoundBioseq>,
}

/// The letters of a query's SAM records where the scope finds a query for some of its subjects:
/// those subjects' are the found queries' (`FoundBioseq::letters`), the others' are `letters`'.
pub(crate) struct FoundLetters<'l, 'f> {
    pub letters: &'l mut dyn SamLetters,
    /// By subject index: the Bioseq that the scope finds for it.
    pub found: &'l [(usize, &'f crate::report::shown_bioseq::FoundBioseq)],
}

impl SamLetters for FoundLetters<'_, '_> {
    fn letters(
        &mut self,
        row: SamRow,
        index: usize,
        from: usize,
        to: usize,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        match self.found.iter().find(|(s_idx, _)| *s_idx == index) {
            Some((_, bioseq)) if row == SamRow::Subject => {
                // `from` and `to` lie within the found query's length (`SamDocument::query`).
                let letters = bioseq.letters().get(from..to).ok_or_else(|| {
                    anyhow::anyhow!("a SAM record lies outside its found query's letters")
                })?;
                out.extend_from_slice(letters);
                Ok(())
            }
            _ => self.letters.letters(row, index, from, to, out),
        }
    }
}

/// No letters (the specification has no `SQ`).
#[cfg(test)]
pub struct NoLetters;

#[cfg(test)]
impl SamLetters for NoLetters {
    fn letters(&mut self, _: SamRow, _: usize, _: usize, _: usize, _: &mut Vec<u8>) -> Result<()> {
        Ok(())
    }
}

/// The scores of a Seq-align that its record's tags show (`CSAM_CIGAR_Formatter::AddRow`): the
/// first score of each name in the Seq-align's list (`GetIntScore` of an integer, `GetFloatScore`
/// of a real), `None` where the list has none.
///
/// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:161-176, :247-279
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SamScores {
    /// "score" (`AS`).
    pub score: Option<i32>,
    /// "e_value" (`EV`).
    pub evalue: Option<f64>,
    /// "bit_score" (`BS`).
    pub bit_score: Option<f64>,
    /// "num_ident" (`PI`, with the aligned length).
    pub num_ident: Option<i32>,
}

/// One Seq-align of a BLAST archive's result set as the SAM formatter reads it
/// ([`SamDocument::query_aligns`]): its Dense-seg of two rows (a Dense-diag Seq-align's
/// Dense-diags joined, `CreateDensegFromDendiag`) in record coordinates.
#[derive(Clone, Copy, Debug)]
pub struct SamAlign<'d> {
    /// The subject (index into the call's subjects).
    pub subject: usize,
    /// The Dense-seg: its starts two per segment (query row, subject row; `-1` for a gap), its
    /// lengths and the rows' strands in the first segment.
    pub dense_seg: &'d PairDenseg,
    pub scores: SamScores,
    /// The e-value that `GetAlnScores` reads for the sort of the default mode, `None` where it
    /// throws.
    pub sort_evalue: Option<f64>,
}

/// How the record coordinates are read from the segments: the range starts added to the rows
/// (`offsets`; to every start, also a gap's, where the Seq-align is a Dense-diag one:
/// `offset_gaps`), and whether the segments are a translated search's Std-segs (`std_segs`: the
/// sort reads the lowest start of the query rows).
#[derive(Clone, Copy, Debug)]
struct SegmentRead {
    offsets: [SubjectPos; 2],
    offset_gaps: bool,
    std_segs: bool,
}

/// Bytes held in blocks of one MiB, so a long document never copies what it holds.
#[derive(Default)]
struct ChunkedBytes {
    blocks: Vec<Vec<u8>>,
}

impl ChunkedBytes {
    const BLOCK: usize = 1 << 20;

    fn is_empty(&self) -> bool {
        self.blocks.is_empty()
    }

    fn push(&mut self, bytes: &[u8]) {
        match self.blocks.last_mut() {
            Some(last) if last.capacity() - last.len() >= bytes.len() => {
                last.extend_from_slice(bytes)
            }
            _ => {
                let mut block = Vec::with_capacity(Self::BLOCK.max(bytes.len()));
                block.extend_from_slice(bytes);
                self.blocks.push(block);
            }
        }
    }
}

/// A rendered record of one query, before the sort of the default mode.
struct Rendered {
    /// The lesser of `GetSeqStart` and `GetSeqStop` of the query row (row 0), or `None` when
    /// every segment has a negative query start (so `SortHspByMasterStartAscending` throws
    /// `CDense_seg::GetSeqStop(): Row is empty` when two or more records are sorted), then the
    /// Seq-align's e-value: its last HSP's (`SortHspByMasterStartAscending`).
    start: Option<i32>,
    evalue: f64,
    /// The bytes of the record in `Scratch::buf` (never empty: a record ends with its newline),
    /// or, empty, where NCBI's formatter throws as it makes the record
    /// (`SamDocument::query_aligns`): its start is then the index of the exception among the
    /// query's ([`Rendered::stop`]; no field of its own, so that the searches' records, which
    /// never throw, take no more memory).
    bytes: std::ops::Range<usize>,
    /// The subject of the record (index into the call's subjects).
    subject: usize,
}

impl Rendered {
    /// The index of the exception among the query's where NCBI's formatter throws as it makes
    /// the record, or `None` for a record of bytes.
    fn stop(&self) -> Option<usize> {
        self.bytes.is_empty().then_some(self.bytes.start)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-65
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
/// A record of one query as the default mode's sort reads it (`x_Print` with `m_refRow` 1:
/// `list::sort` by `SortHspByMasterStartAscending`, before the formatter makes any record): the
/// lesser of `GetSeqStart` and `GetSeqStop` of its query row (`None`: the row is empty, and
/// `GetSeqStop` throws), and its e-value (`GetAlnScores`, which the comparator reads for two
/// records of the same start only; `None` where it does not read). [`MasterStart::order`] is the
/// one order of those records: of the records that `SamDocument::query_aligns` writes (its check
/// of the scores, [`sort_reads_unread_scores`], and `add_rows`' sort, [`master_start_cmp`]), and
/// of the lookups that NCBI's formatter makes record by record, which blast_formatter's scope
/// replays (`sam_archive::record_order`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct MasterStart {
    pub(crate) start: Option<i32>,
    pub(crate) evalue: Option<f64>,
}

impl MasterStart {
    /// The record of an archive's Seq-align whose Dense-seg reads as `dense_seg` (a Dense-diag
    /// Seq-align's Dense-diags joined, `CreateDensegFromDendiag`) and whose e-value is `evalue`:
    /// its start as `SamDocument::query_aligns` renders the record (`query_row_start` of its
    /// segments, without range offsets); `segments` is a reused buffer.
    pub(crate) fn of_archive(
        dense_seg: &PairDenseg,
        evalue: Option<f64>,
        segments: &mut Segments,
    ) -> Self {
        segments.set_dense_seg(dense_seg);
        MasterStart {
            start: query_row_start(segments, 0, true),
            evalue,
        }
    }

    /// The order of the default mode's sort of one query's records `records` (by index, `list::sort`
    /// is stable; fewer than two are never compared), `None` where the sort throws: it compares a
    /// record whose scores do not read with one of its own start, or a record's query row is
    /// empty. The report then ends in that query, before its first record.
    pub(crate) fn order(records: &[MasterStart]) -> Option<Vec<usize>> {
        let mut order: Vec<usize> = (0..records.len()).collect();
        if records.len() < 2 {
            return Some(order);
        }
        let keys = || {
            records
                .iter()
                .map(|record| (record.start, record.evalue.is_some()))
        };
        if sort_reads_unread_scores(keys) || records.iter().any(|record| record.start.is_none()) {
            return None;
        }
        order.sort_by(|&a, &b| {
            let key = |at: usize| (records[at].start, records[at].evalue.unwrap_or(-1.0));
            master_start_cmp(key(a), key(b))
        });
        Some(order)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
/// Whether the sort of the default mode ([`MasterStart::order`]) keeps the records of one query's
/// `aligns` in their order: also where it throws, as the report then ends in that query before it
/// reads a subject.
pub(crate) fn in_start_order(aligns: &[SamAlign<'_>]) -> bool {
    let mut segments = Segments::default();
    let records: Vec<MasterStart> = (aligns.iter())
        .map(|align| MasterStart::of_archive(align.dense_seg, align.sort_evalue, &mut segments))
        .collect();
    MasterStart::order(&records).is_none_or(|order| order.is_sorted())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
/// Whether the default mode's sort of one query's records (two or more), each `(start, whether
/// its scores read)` of `records` ([`MasterStart`]), reads scores that do not read: the
/// comparator reads the scores (`GetAlnScores`) of two records of the same start only, and a
/// sorted list compares each record with a neighbour of its own start where it has one.
fn sort_reads_unread_scores<I>(records: impl Fn() -> I) -> bool
where
    I: Iterator<Item = (Option<i32>, bool)>,
{
    records()
        .any(|(start, read)| !read && records().filter(|&(other, _)| other == start).count() >= 2)
}

/// `SortHspByMasterStartAscending` of two records, each `(start, e-value)` ([`MasterStart`]; an
/// e-value that does not read is never compared, [`sort_reads_unread_scores`]): by start, then by
/// e-value for the same start.
fn master_start_cmp(a: (Option<i32>, f64), b: (Option<i32>, f64)) -> std::cmp::Ordering {
    a.0.cmp(&b.0)
        .then(a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal))
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:235-237
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1408-1409
/// `CDense_seg::GetSeqStop(): Row is empty` thrown when `SortHspByMasterStartAscending` sorts
/// SAM records in default query-reference mode and encounters a Dense-seg whose query row has
/// no segment with start >= 0 (GCC evaluates `GetSeqStop` before `GetSeqStart` when taking
/// the minimum of row 0's start and stop).
#[cold]
#[inline(never)]
fn dense_seg_empty_row_stop() -> crate::ncbi_exception::NcbiException {
    crate::algorithm::blastn::left_of_query::dense_seg_empty_row_stop()
}

/// Where NCBI's formatter throws as it makes a record (`SamDocument::query_aligns`).
struct RecordStop {
    error: anyhow::Error,
    /// Whether the record's reference is listed in `@SQ` before the throw: at the letters it is
    /// (`AddRow` lists it first); at the Bioseq handle of the subject
    /// ([`SamLetters::handle_throws`]) only where the query is the reference, as `AddRow` asks
    /// the reference's handle before it lists it.
    subject_listed: bool,
}

/// Buffers reused from HSP to HSP and from query to query.
#[derive(Default)]
struct Scratch {
    segments: Segments,
    rows: Vec<Rendered>,
    buf: Vec<u8>,
    letters: Vec<u8>,
    name: Vec<u8>,
    /// The CIGAR's operations and counts (`TSeqPos`).
    ops: Vec<(u8, u32)>,
}

/// The document of a run.
pub struct SamDocument {
    spec: SamSpec,
    /// The `@PG` line without its CL tag and newline: `@PG\tID:0\tVN:<version>`.
    program: Vec<u8>,
    /// The `PN` tag of the `@PG` line: the options' program (`blastn`, or `tblastx` for a TBLASTX
    /// strategy that BLASTN's application runs).
    program_name: &'static str,
    /// The application that LOSAT's refusals name; `None`: `program_name`.
    application: Option<&'static str>,
    /// The raw command line: every argument followed by one space; `None`: no CL tag.
    command_line: Option<Vec<u8>>,
    /// The `@SQ` lines, one per reference in order of first appearance.
    sq: Vec<u8>,
    listed: Listed,
    body: ChunkedBytes,
    scratch: Scratch,
}

impl SamDocument {
    /// A document for `spec`, the program `blastn` of version `version` (`2.17.0+`), and the
    /// command line that the `@PG` line shows (`None`: NCBI's formatter without one writes no
    /// CL tag; an empty line is the same).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2460-2466
    pub fn new(spec: SamSpec, version: &str, command_line: Option<Vec<u8>>) -> Self {
        Self {
            spec,
            program: format!("@PG\tID:0\tVN:{version}").into_bytes(),
            program_name: "blastn",
            application: None,
            command_line: command_line.filter(|line| !line.is_empty()),
            sq: Vec::new(),
            listed: Listed::default(),
            body: ChunkedBytes::default(),
            scratch: Scratch::default(),
        }
    }

    /// The document of the options' program `program` (its `PN` tag): BLASTN's unless the strategy
    /// that BLASTN's application runs is another program's.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2460-2466
    pub fn for_program(mut self, program: crate::blastinput::app::Program) -> Self {
        self.program_name = program.ncbi_name();
        self
    }

    /// The document that the application `application` writes, by its name in LOSAT's refusals.
    pub fn of_application(mut self, application: &'static str) -> Self {
        self.application = Some(application);
        self
    }

    /// Adds the records of one query's final hit list: `hsps`, grouped by subject in the
    /// Seq-align order, `subjects` indexed by `HspRecord::subject`. `run` says whether the
    /// subjects are remapped (`-subject`) and whether the search is gapped (a Seq-align and a
    /// record per HSP) or ungapped (a Seq-align and a record per subject: its run of HSPs).
    /// Returns the number of Seq-aligns that the formatter could not convert (a translated search's
    /// subject whose Std-segs change a row's strand: no record, one post each, `0` for the other
    /// searches).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-82
    pub fn query(
        &mut self,
        run: &RunRecord<'_>,
        query: &SamSequence<'_>,
        subjects: &[SamSequence<'_>],
        hsps: &[HspRecord<'_>],
        letters: &mut dyn SamLetters,
    ) -> Result<usize> {
        // NCBI's `CSAM_CIGAR_Formatter` of the call: its set of the Bioseqs listed.
        self.listed.call_bioseqs.clear();
        if hsps.is_empty() {
            return Ok(0);
        }
        let mut scratch = self.take_scratch();
        let result = (|| -> Result<usize> {
            let mut failed = 0;
            for align in seq_align_hsps(run, hsps) {
                let subject = align[0].subject as usize;
                if !self.render(run, query, &subjects[subject], align, letters, &mut scratch)? {
                    failed += 1;
                    continue;
                }
                scratch.rows.last_mut().expect("a row was rendered").subject = subject;
            }
            self.add_rows(query, subjects, &mut scratch, Vec::new())?;
            Ok(failed)
        })();
        self.keep_scratch(scratch);
        result
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:54-82
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1150-1210
    /// Adds the records of one result set of a BLAST archive (`blast_formatter -outfmt 17`,
    /// `CBlast_SAM_Formatter::Print`): `aligns` in the set's order, each a Seq-align's Dense-seg as
    /// the formatter reads it (a Dense-diag Seq-align's Dense-diags joined into one,
    /// `CreateDensegFromDendiag`), whose rows hold the record coordinates (no range offsets);
    /// `subjects` indexed by `SamAlign::subject`. The default mode sorts the records as the
    /// search's (`query`): `Ok(false)`, and nothing added, where that sort compares a Seq-align
    /// whose scores `GetAlnScores` does not read (`SamAlign::sort_evalue` `None`) with one of the
    /// same start, on which NCBI's comparator throws.
    pub fn query_aligns(
        &mut self,
        query: &SamSequence<'_>,
        subjects: &[SamSequence<'_>],
        aligns: &[SamAlign<'_>],
        letters: &mut dyn SamLetters,
    ) -> Result<bool> {
        self.listed.call_bioseqs.clear();
        if aligns.is_empty() {
            return Ok(true);
        }
        let mut scratch = self.take_scratch();
        let result = (|| -> Result<bool> {
            let read = SegmentRead {
                offsets: [0, 0],
                offset_gaps: false,
                std_segs: false,
            };
            // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-235
            // NCBI's exceptions as the records read their letters (`AddRow`, a Bioseq of the
            // archive whose letters do not read) or ask the subject's Bioseq handle
            // (`SamLetters::handle_throws`): the formatter sorts first and makes the records in
            // that order, so a record that throws is kept in its place (`Rendered::stop`).
            let mut stops: Vec<RecordStop> = Vec::new();
            for align in aligns {
                scratch.segments.set_dense_seg(align.dense_seg);
                let begin = scratch.buf.len();
                let subject = &subjects[align.subject];
                let rendered = match letters.handle_throws(subject.index) {
                    Some(error) => Err(RecordStop {
                        error,
                        subject_listed: false,
                    }),
                    None => self
                        .render_segments(
                            [query, subject],
                            read,
                            &align.scores,
                            align.sort_evalue.unwrap_or(-1.0),
                            letters,
                            &mut scratch,
                        )
                        .map_err(|error| RecordStop {
                            error,
                            subject_listed: true,
                        }),
                };
                match rendered {
                    Ok(()) => {}
                    Err(stop)
                        if !stop.subject_listed
                            || stop
                                .error
                                .downcast_ref::<crate::cli::NativeError>()
                                .is_some() =>
                    {
                        scratch.buf.truncate(begin);
                        scratch.rows.push(Rendered {
                            start: query_row_start(&scratch.segments, 0, true),
                            evalue: align.sort_evalue.unwrap_or(-1.0),
                            bytes: stops.len()..stops.len(),
                            subject: 0,
                        });
                        stops.push(stop);
                    }
                    Err(stop) => return Err(stop.error),
                }
                scratch.rows.last_mut().expect("a row was rendered").subject = align.subject;
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
            // Where the sort compares a record whose scores do not read (`MasterStart::order`),
            // nothing is added.
            if !self.spec.subject_as_reference && scratch.rows.len() >= 2 {
                let records = || {
                    (scratch.rows.iter())
                        .zip(aligns)
                        .map(|(row, align)| (row.start, align.sort_evalue.is_some()))
                };
                if sort_reads_unread_scores(records) {
                    return Ok(false);
                }
            }
            self.add_rows(query, subjects, &mut scratch, stops)?;
            Ok(true)
        })();
        self.keep_scratch(scratch);
        result
    }

    /// The buffers of a query's records, emptied.
    fn take_scratch(&mut self) -> Scratch {
        let mut scratch = std::mem::take(&mut self.scratch);
        scratch.rows.clear();
        scratch.buf.clear();
        scratch
    }

    /// Keeps the buffers of a query's records for the next query.
    fn keep_scratch(&mut self, mut scratch: Scratch) {
        // A huge query (a chromosome against a chromosome) renders its records here before they
        // are copied into the body: its buffers do not keep that capacity for the rest of the run.
        const KEEP_BYTES: usize = 4 << 20;
        const KEEP_ROWS: usize = 1 << 16;
        if scratch.buf.capacity() > KEEP_BYTES {
            scratch.buf.clear();
            scratch.buf.shrink_to(KEEP_BYTES / 4);
        }
        if scratch.letters.capacity() > KEEP_BYTES {
            scratch.letters.clear();
            scratch.letters.shrink_to(KEEP_BYTES / 4);
        }
        if scratch.rows.capacity() > KEEP_ROWS {
            scratch.rows.clear();
            scratch.rows.shrink_to(KEEP_ROWS / 4);
        }
        self.scratch = scratch;
    }

    /// Adds the rendered records of one query (`scratch.rows`) to the document: sorted by the
    /// start of the query row and the e-value in the default mode (`x_Print` with `m_refRow` 1,
    /// `SortHspByMasterStartAscending`), each record's reference listed in `@SQ` the first time it
    /// is seen. A record that threw (`Rendered::stop`, an index into `stops`) ends the query there
    /// with its exception, after its reference is listed (`AddRow` lists it before it reads the
    /// letters) unless the reference is the subject whose handle throws
    /// (`RecordStop::subject_listed`): the records before it stay in the document. With `SR` a
    /// reference whose Bioseq handle is empty (`EmptyHandle`) ends the query in the same way before
    /// it is listed (LOSAT's refusal of NCBI's null pointer exception).
    fn add_rows(
        &mut self,
        query: &SamSequence<'_>,
        subjects: &[SamSequence<'_>],
        scratch: &mut Scratch,
        mut stops: Vec<RecordStop>,
    ) -> Result<()> {
        if !self.spec.subject_as_reference && scratch.rows.len() >= 2 {
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
            // `list::sort` compares every element when len >= 2; a record with an empty query
            // row throws `CDense_seg::GetSeqStop(): Row is empty` before any record of this
            // query is added to the document (earlier queries stay in `self.body` and are
            // flushed by `~CSAM_Formatter`).
            if scratch.rows.iter().any(|row| row.start.is_none()) {
                return Err(crate::cli::NativeError::exception(&dense_seg_empty_row_stop()).into());
            }
            // `list::sort` is stable (`MasterStart`).
            scratch
                .rows
                .sort_by(|a, b| master_start_cmp((a.start, a.evalue), (b.start, b.evalue)));
        }
        if !self.spec.subject_as_reference && !scratch.rows.is_empty() {
            self.list_reference(query, &mut scratch.name)?;
        }
        for row in &scratch.rows {
            let stop = row.stop().map(|stop| stops.swap_remove(stop));
            if self.spec.subject_as_reference
                && stop.as_ref().is_none_or(|stop| stop.subject_listed)
            {
                self.list_reference(&subjects[row.subject], &mut scratch.name)?;
            }
            if let Some(stop) = stop {
                return Err(stop.error);
            }
            self.body.push(&scratch.buf[row.bytes.clone()]);
        }
        Ok(())
    }

    /// Lists `reference` in `@SQ` the first time it is seen ([`SamKey`]). A reference whose
    /// Bioseq handle is empty (`SamKey::Empty`) is LOSAT's refusal of NCBI's null pointer
    /// exception, with nothing listed.
    ///
    /// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:181-187, :445-452
    fn list_reference(&mut self, reference: &SamSequence<'_>, name: &mut Vec<u8>) -> Result<()> {
        // `AddRow` reads the length of the reference's Bioseq for its `@SQ` line before it makes
        // the record: the null pointer of an empty handle (`EmptyHandle`).
        match self.listed.first(reference, self.spec.subject_as_reference) {
            Ok(true) => {}
            Ok(false) => return Ok(()),
            Err(empty) => {
                let application = self.application.unwrap_or(self.program_name);
                return Err(empty.reference_refusal(application));
            }
        }
        name.clear();
        reference.record.name(name);
        self.sq.extend_from_slice(b"@SQ\tSN:");
        self.sq.extend_from_slice(name);
        self.sq.extend_from_slice(b"\tLN:");
        push_int(&mut self.sq, reference.length);
        self.sq.push(b'\n');
        Ok(())
    }

    /// Renders the record of one Seq-align into `scratch` (`CSAM_CIGAR_Formatter::AddRow` after
    /// `CCIGAR_Formatter::x_FormatLine`): `align` is a gapped search's HSP, or an ungapped
    /// search's HSPs of one subject in the Seq-align's order. `false`: the formatter cannot convert
    /// the Seq-align (a translated search's Std-segs on different strands of a row), nothing is
    /// rendered.
    fn render(
        &self,
        run: &RunRecord<'_>,
        query: &SamSequence<'_>,
        subject: &SamSequence<'_>,
        align: &[HspRecord<'_>],
        letters: &mut dyn SamLetters,
        scratch: &mut Scratch,
    ) -> Result<bool> {
        let (SamId::Query(query_record), SamId::Subject(subject_record)) =
            (&query.record, &subject.record)
        else {
            unreachable!("the first row is the query and the second the subject")
        };
        // A translated search's Seq-align is made of Std-segs, and its Dense-seg of `CreateDensegFromStdseg`.
        let translated = !run.gapped && !untranslated(run.program);
        if run.gapped {
            debug_assert_eq!(align.len(), 1, "a gapped search's Seq-align holds one HSP");
            gapped_segments(
                run,
                query_record,
                subject_record,
                &align[0],
                &mut scratch.segments,
            );
        } else if translated {
            if translated_segments(query_record, subject_record, align, &mut scratch.segments)
                .is_err()
            {
                return Ok(false);
            }
        } else {
            ungapped_segments(query_record, subject_record, align, &mut scratch.segments);
        }
        // The tags read the first of each score of the Seq-align (`AddRow`): its first HSP's. For
        // an ungapped search `CreateDensegFromDendiag` joins the HSPs' score lists into the
        // Dense-seg's scores and `Print` swaps them into the Seq-align's, each list with a score,
        // an e-value, a bit score and a number of identities (a BLASTN HSP has no sum statistics).
        // The Seq-align that `AddRow` reads holds no score where it is a translated search's (its
        // scores are the Std-segs'): NM alone.
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:71-74
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:247-279
        let hsp = &align[0];
        let scores = if translated {
            SamScores::default()
        } else {
            SamScores {
                score: Some(hsp.score),
                evalue: Some(seqalign_evalue(hsp.evalue)),
                bit_score: Some(hsp.bit_score),
                num_ident: Some(hsp.num_ident),
            }
        };
        // The sort reads the last e-value of the Seq-align's scores (`GetAlnScores`), which a
        // translated search's Seq-align (Std-segs, sorted before the conversion) holds at its
        // first Std-seg.
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:229-270
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:815-845
        let scored = if translated {
            &align[0]
        } else {
            align.last().expect("a Seq-align holds an HSP")
        };
        let read = SegmentRead {
            offsets: [SubjectPos::from(query_record.offset), subject_record.offset],
            offset_gaps: !run.gapped,
            std_segs: translated,
        };
        self.render_segments(
            [query, subject],
            read,
            &scores,
            seqalign_evalue(scored.evalue),
            letters,
            scratch,
        )?;
        Ok(true)
    }

    /// Renders the record of the Dense-seg in `scratch.segments` (`CSAM_CIGAR_Formatter::AddRow`
    /// after `CCIGAR_Formatter::x_FormatLine`) between `rows` (the query, then the subject) with
    /// the tags of `scores`, and keeps the sort key of the default mode: the start of the query
    /// row and `sort_evalue`.
    #[inline]
    fn render_segments(
        &self,
        rows: [&SamSequence<'_>; 2],
        read: SegmentRead,
        scores: &SamScores,
        sort_evalue: f64,
        letters: &mut dyn SamLetters,
        scratch: &mut Scratch,
    ) -> Result<()> {
        let [query, subject] = rows;
        let segments = &scratch.segments;
        let lens = segments.lens();
        let strands = segments.strands();
        let offsets = read.offsets;
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_diag.cpp:72-90
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:910-917
        // `CDense_diag::OffsetRow` adds the range offset unconditionally (unsigned `TSeqPos`),
        // whereas `CDense_seg::OffsetRow` only shifts starts >= 0.
        let start_of = |seg: usize, row: usize| -> SubjectPos {
            let start = segments.start(2 * seg + row);
            if read.offset_gaps || start >= 0 {
                start.wrapping_add(offsets[row])
            } else {
                start
            }
        };
        // The reference row and the target row (`FormatByTargetRow` with `m_refRow`).
        let subject_ref = self.spec.subject_as_reference;
        let (tgt_row, ref_row) = if subject_ref { (0, 1) } else { (1, 0) };
        // `StrandSign` of `row`: the row's strand in the first segment.
        let reverse = (strands[tgt_row] == Strand::Minus) != (strands[ref_row] == Strand::Minus);
        let ref_minus = strands[ref_row] == Strand::Minus;
        let numseg = lens.len();
        // The CIGAR (`CCIGAR_Formatter::x_FormatLine`, widths 1), merging neighbours of the
        // same type; the ranges of the rows are the unions of their segments. The counts and the
        // aligned length (`GetAlignLength` with false, the lengths of the segments without a gap) are
        // `TSeqPos` sums, which wrap at 2^32: an ungapped subject's record adds up all its HSPs,
        // whose diagonals may cover the same letters many times (a long tandem repeat).
        // NCBI reference (598d8ae6): c++/src/objtools/format/cigar_formatter.cpp:164, :324-346
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:173-186
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:1867-1892
        let ops = &mut scratch.ops;
        ops.clear();
        let mut ref_range: Option<(i64, i64)> = None;
        let mut tgt_range: Option<(i64, i64)> = None;
        let mut aligned: u32 = 0;
        for idx in 0..numseg {
            let seg = if ref_minus { numseg - idx - 1 } else { idx };
            let len = i64::from(lens[seg]);
            let count = lens[seg] as u32;
            let ref_start = start_of(seg, ref_row);
            let tgt_start = start_of(seg, tgt_row);
            // `CAlnMap::GetSegType` treats any start < 0 as a gap, whereas
            // `CDense_seg::GetAlignLength` without gaps only skips `GAP_VALUE` (`-1`).
            let ref_seq = ref_start >= 0;
            let tgt_seq = tgt_start >= 0;
            if ref_start != GAP_VALUE && tgt_start != GAP_VALUE {
                aligned = aligned.wrapping_add(count);
            }
            let kind = if tgt_seq && !ref_seq {
                b'I'
            } else if !tgt_seq && ref_seq {
                b'D'
            } else if tgt_seq && ref_seq {
                b'M'
            } else {
                continue;
            };
            if ref_seq {
                let (from, to) = (ref_start, ref_start + len);
                ref_range = Some(match ref_range {
                    Some((r_from, r_to)) => (r_from.min(from), r_to.max(to)),
                    None => (from, to),
                });
            }
            if tgt_seq {
                let (from, to) = (tgt_start, tgt_start + len);
                tgt_range = Some(match tgt_range {
                    Some((t_from, t_to)) => (t_from.min(from), t_to.max(to)),
                    None => (from, to),
                });
            }
            match ops.last_mut() {
                Some((last, sum)) if *last == kind => *sum = sum.wrapping_add(count),
                _ => ops.push((kind, count)),
            }
        }
        // NCBI reference (598d8ae6): c++/include/util/range.hpp:290-309
        // An empty `CAlnMap::TSignedRange` has `GetFrom() == GetToOpen() == i32::MAX`.
        let empty_range = (i64::from(i32::MAX), i64::from(i32::MAX));
        let ref_from = ref_range.map(|(from, _)| from);
        let ref_range = ref_range.unwrap_or(empty_range);
        let tgt_range = tgt_range.unwrap_or(empty_range);
        // NM: `m_NumDif`, an `int`, adds the count of each operation other than M (`AddSegment`).
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:150-157
        let num_dif = ops
            .iter()
            .filter(|(kind, _)| *kind != b'M')
            .fold(0i32, |sum, &(_, count)| sum.wrapping_add(count as i32));
        // The target's clips (`AddRow`).
        let (target, reference) = if subject_ref {
            (query, subject)
        } else {
            (subject, query)
        };
        let target_length = target.length;
        // An empty handle (`SamKey::Empty`): no clip after the range, `N` letters.
        let empty_handle = matches!(target.key, SamKey::Empty(_));
        let mut clip_front: Option<i64> = None;
        let mut clip_back: Option<i64> = None;
        if tgt_range.0 > 0 {
            if reverse {
                clip_back = Some(tgt_range.0);
            } else {
                clip_front = Some(tgt_range.0);
            }
        }
        if !empty_handle && tgt_range.1 < target_length {
            if reverse {
                clip_front = Some(target_length - tgt_range.1);
            } else {
                clip_back = Some(target_length - tgt_range.1);
            }
        }
        // SEQ (`fSAM_SeqData`).
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:222-233
        // NCBI reference (598d8ae6): c++/include/objmgr/seq_vector_ci.hpp:517-525
        // `CSeqVector` reads no letter at or past the target's length (`x_SetPos` stops at its
        // size). The target's range passes its end only for a query (`-outfmt "17 SR"`) whose
        // HSP NCBI keeps outside its context (remaining-gaps X1b-p): on the plus strand the
        // letters before the end are read, on the minus strand the unsigned start
        // `length - to` wraps past the stop and nothing is (an empty SEQ, not `*`).
        let want_letters = self.spec.sequence;
        scratch.letters.clear();
        if want_letters && empty_handle {
            // An empty handle: NCBI writes one `N` for each position of the target's range
            // (sam_formatter.cpp:222-233); the range of an aligned target is never empty.
            let count = (tgt_range.1 - tgt_range.0).max(0) as usize;
            scratch.letters.resize(count, b'N');
        } else if want_letters {
            let row = if subject_ref {
                SamRow::Query
            } else {
                SamRow::Subject
            };
            let (from, to) = if reverse && tgt_range.1 > target_length {
                (0, 0)
            } else {
                (
                    tgt_range.0.min(target_length),
                    tgt_range.1.min(target_length),
                )
            };
            if from < to {
                letters.letters(
                    row,
                    target.index,
                    from as usize,
                    to as usize,
                    &mut scratch.letters,
                )?;
            }
            if reverse {
                reverse_complement(&mut scratch.letters);
            }
        }
        // The record.
        let begin = scratch.buf.len();
        let buf = &mut scratch.buf;
        target.record.name(buf);
        buf.push(b'\t');
        buf.extend_from_slice(if reverse { b"16" } else { b"0" });
        buf.push(b'\t');
        reference.record.name(buf);
        buf.push(b'\t');
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:193-196
        // Adding 1 to the reference range start wraps in 32-bit signed `TSignedSeqPos`,
        // sign-extends to 64-bit, and prints as unsigned `Uint8`: `18446744071562067968` for an
        // empty reference range (its start is `i32::MAX`). A start of a reference of 2^31 letters
        // or more is its value plus 1 (line RG-D2 item ls, Owner Q-LS-OUT=A, 2026-11-30): only
        // the empty range wraps, every start below 2^31-1 is the same either way.
        let pos = match ref_from {
            Some(from) => from as u64 + 1,
            None => ((ref_range.0 as i32).wrapping_add(1) as i64) as u64,
        };
        push_u64(buf, pos);
        buf.extend_from_slice(b"\t255\t");
        if let Some(front) = clip_front {
            push_int(buf, front);
            buf.push(b'H');
        }
        for &(kind, count) in ops.iter() {
            push_int(buf, i64::from(count));
            buf.push(kind);
        }
        if let Some(back) = clip_back {
            push_int(buf, back);
            buf.push(b'H');
        }
        buf.extend_from_slice(b"\t*\t0\t0\t");
        if want_letters {
            buf.extend_from_slice(&scratch.letters);
        } else {
            buf.push(b'*');
        }
        buf.extend_from_slice(b"\t*");
        // The tags: AS, EV, NM, PI, BS, in the order of the code (`AS + EV + NM + PI + BS`), each
        // where the Seq-align's list has that score.
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:247-279
        if let Some(score) = scores.score {
            buf.extend_from_slice(b"\tAS:i:");
            push_int(buf, i64::from(score));
        }
        if let Some(evalue) = scores.evalue {
            buf.extend_from_slice(b"\tEV:f:");
            push_g(buf, evalue);
        }
        buf.extend_from_slice(b"\tNM:i:");
        push_int(buf, i64::from(num_dif));
        if let Some(num_ident) = scores.num_ident {
            buf.extend_from_slice(b"\tPI:f:");
            // `len`, an `int`, is `GetAlignLength` of `aln` with false: from 2^31 on the length is negative, and so is PI
            // (NCBI BLAST+ 2.17.0 writes `PI:f:-0.01` for a subject whose HSPs add up to 2152959968).
            // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:267-276
            let len = aligned as i32;
            let identity = if num_ident == len {
                100.0
            } else {
                f64::min(99.99, 100.0 * f64::from(num_ident) / f64::from(len))
            };
            push_fixed2(buf, identity);
        }
        if let Some(bit_score) = scores.bit_score {
            buf.extend_from_slice(b"\tBS:f:");
            push_g(buf, bit_score);
        }
        buf.push(b'\n');
        let end = buf.len();
        // The start of the sorted row: a translated search's is the lowest start of the Std-segs'
        // query rows (`GetSeqStart` and `GetSeqStop` of a Std-seg alignment combine the rows' ranges).
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1402-1430
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:152-300
        let start = if read.std_segs {
            Some(translated_row_start(segments, offsets[0]))
        } else {
            query_row_start(segments, offsets[0], !read.offset_gaps)
        };
        scratch.rows.push(Rendered {
            start,
            evalue: sort_evalue,
            bytes: begin..end,
            subject: 0,
        });
        Ok(())
    }

    /// Writes the document and empties it: nothing when no record was added and no reference
    /// listed; else `@HD`, the `@SQ` lines, `@PG` and the records. A second call writes nothing.
    pub fn finish(&mut self, out: &mut dyn Write) -> io::Result<()> {
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:409
        // A reference listed without a record (its record threw) writes the header too.
        if self.body.is_empty() && self.sq.is_empty() {
            return Ok(());
        }
        if self.spec.subject_as_reference {
            out.write_all(b"@HD\tVN:1.2\tGO:query\n")?;
        } else {
            out.write_all(b"@HD\tVN:1.2\tSO:coordinate\tGO:reference\n")?;
        }
        write_lines(out, &std::mem::take(&mut self.sq))?;
        out.write_all(&self.program)?;
        if let Some(command_line) = self.command_line.as_deref() {
            out.write_all(b"\tCL:")?;
            out.write_all(command_line)?;
        }
        out.write_all(b"\tPN:")?;
        out.write_all(self.program_name.as_bytes())?;
        out.write_all(b"\n")?;
        for block in std::mem::take(&mut self.body.blocks) {
            write_lines(out, &block)?;
        }
        self.listed.clear();
        Ok(())
    }

    /// Whether the document holds a record.
    pub fn has_records(&self) -> bool {
        !self.body.is_empty()
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:416-418, :437-439
/// Inserts `lines`, whole lines, as NCBI's formatter does (`CSAM_Formatter::Flush` inserts each
/// header line and record, then its newline), so that standard output writes them as NCBI's
/// stream does (`report::ostream`: lines inserted at once are one write of their whole blocks
/// where NCBI writes each block as it fills, and a long line, alone, is written as NCBI's is).
fn write_lines(out: &mut dyn Write, lines: &[u8]) -> io::Result<()> {
    for line in lines.split_inclusive(|&byte| byte == b'\n') {
        let (text, newline) = line.split_at(line.len() - usize::from(line.ends_with(b"\n")));
        out.write_all(text)?;
        out.write_all(newline)?;
    }
    Ok(())
}

/// The lesser of `GetSeqStart` and `GetSeqStop` of the Seq-align's query row (row 0), in record coordinates
/// (`offset` added to the starts). Both read the row's strand in the first segment: on the plus
/// strand the start is the first segment's that is not a gap and the stop the end of the last
/// one, on the minus strand the other way round. A gapped HSP's row runs one way, so this is its
/// lowest coordinate; an ungapped search's segments are its subject's HSPs in e-value order, and
/// a lower HSP between the first and the last one is not read. The positions are `TSeqPos`
/// (unsigned).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-238
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_diag.cpp:72-90
/// Returns `None` when every segment of row 0 has a start < 0 after applying `offset`, in which
/// case `CDense_seg::GetSeqStop` and `GetSeqStart` throw `Row is empty`.
fn query_row_start(segments: &Segments, offset: SubjectPos, gapped: bool) -> Option<i32> {
    let lens = segments.lens();
    // A query's start, below 2^31: the truncation is NCBI's `int` sum.
    let start_of = |seg: usize| -> i32 {
        let start = segments.start(2 * seg);
        (if !gapped || start >= 0 {
            start + offset
        } else {
            start
        }) as i32
    };
    let mut rows = (0..lens.len()).filter(|&seg| start_of(seg) >= 0);
    let first = rows.next()?;
    let last = rows.next_back().unwrap_or(first);
    let (start_seg, stop_seg) = if segments.strands()[0] == Strand::Minus {
        (last, first)
    } else {
        (first, last)
    };
    let start = start_of(start_seg) as u32;
    let stop = (start_of(stop_seg).wrapping_add(lens[stop_seg]) as u32).wrapping_sub(1);
    Some(start.min(stop) as i32)
}

/// The lowest start of the query row (row 0) of a translated search's Seq-align, in record
/// coordinates: its Std-segs' intervals (`segments` holds one segment each) start there, and
/// `GetSeqStart` and `GetSeqStop` of the Seq-align are the lowest start and the highest end of the
/// intervals; the lesser of them is the lowest start. A `TSeqPos` (unsigned).
///
/// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:152-300
fn translated_row_start(segments: &Segments, offset: SubjectPos) -> i32 {
    (0..segments.lens().len())
        .map(|seg| (segments.start(2 * seg) + offset) as u32)
        .min()
        .unwrap_or(0) as i32
}

/// Appends the decimal digits of `value`.
fn push_int(out: &mut Vec<u8>, value: i64) {
    out.extend_from_slice(value.to_string().as_bytes());
}

/// Appends the decimal digits of an unsigned `Uint8` (`pos` in `sam_formatter.cpp:193-196`).
fn push_u64(out: &mut Vec<u8>, value: u64) {
    out.extend_from_slice(value.to_string().as_bytes());
}

/// The reverse complement of upper case IUPAC letters, in place (`eNa_strand_minus` of
/// `CSeqVector` in `eCoding_Iupac`).
pub fn reverse_complement(letters: &mut [u8]) {
    letters.reverse();
    for letter in letters {
        *letter = match *letter {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'R' => b'Y',
            b'Y' => b'R',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            other => other,
        };
    }
}

/// `%.2f` (`NStr::DoubleToString` of `value` with 2 digits).
fn push_fixed2(out: &mut Vec<u8>, value: f64) {
    out.extend_from_slice(format!("{value:.2}").as_bytes());
}

/// C's `%g` (precision 6), which `NStr::DoubleToString` of `value` prints.
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:2316-2340
pub fn push_g(out: &mut Vec<u8>, value: f64) {
    if value.is_nan() {
        out.extend_from_slice(if value.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
        return;
    }
    if value.is_sign_negative() {
        out.push(b'-');
    }
    let value = value.abs();
    if value.is_infinite() {
        out.extend_from_slice(b"inf");
        return;
    }
    if value == 0.0 {
        out.push(b'0');
        return;
    }
    // The exponent after rounding to 6 significant digits decides the style.
    let scientific = format!("{value:.5e}");
    let (mantissa, exponent) = scientific.split_once('e').expect("an exponent");
    let exponent: i32 = exponent.parse().expect("a decimal exponent");
    if !(-4..6).contains(&exponent) {
        let mantissa = if mantissa.contains('.') {
            mantissa.trim_end_matches('0').trim_end_matches('.')
        } else {
            mantissa
        };
        out.extend_from_slice(mantissa.as_bytes());
        out.push(b'e');
        out.push(if exponent < 0 { b'-' } else { b'+' });
        let magnitude = exponent.unsigned_abs();
        if magnitude < 10 {
            out.push(b'0');
        }
        out.extend_from_slice(magnitude.to_string().as_bytes());
    } else {
        let places = (5 - exponent) as usize;
        let fixed = format!("{value:.places$}");
        let fixed = if fixed.contains('.') {
            fixed.trim_end_matches('0').trim_end_matches('.')
        } else {
            &fixed
        };
        out.extend_from_slice(fixed.as_bytes());
    }
}

#[cfg(test)]
#[path = "sam_tests.rs"]
mod tests;
