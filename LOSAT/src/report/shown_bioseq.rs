//! The Bioseq that NCBI's places give for a subject's Seq-align id where that is another database
//! sequence, the holder (line DBID hr-2): every record writer reads it for the subject.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-1096
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:380-420
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:350-420
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:120-180
//! The writers take the subject's Bioseq handle from the scope by the Seq-align id
//! (`GetBioseqHandle`): where the scope's places ([`crate::report::db_subject::ScopeWalk`]) give the
//! holder's blob, the names, titles, taxids, length and letters that they write are the
//! holder's; the Seq-align's coordinates, scores and gaps stay the subject's. A program writes it
//! by putting this record, length and letters in the subject's place of its reported subjects
//! (`algorithm::common::database::ShownHolders`), so every writer of the program reads them
//! through the one table it already reads.

use std::sync::Arc;

use crate::report::db_subject::{AllTabularIds, HitLoad, ParsedSubject};
use crate::report::query_bioseq::QueryRecordRef;
use crate::report::tabular::{DeflineIds, TabularTaxonomy};
use crate::seqdb::DbSequence;

/// The Bioseq that the writers read for one reported subject in place of its own (line RG item
/// X7-2, decision XT-X7-2b: the one carrier of another Bioseq's record): the record as NCBI's
/// scope holds it and its source `S`, from which the writers read what is not in the record.
/// - A holder (`S` = [`DbSequence`], line DBID hr-2): one per (holder, B-line, Seq-align id), made
///   where the program reads its reported subjects; the program reads the holder's length and
///   letters by its ordinal id ([`ShownBioseq::ordinal`]).
/// - A query of the batch's scope ([`FoundBioseq`], `S` = [`FoundQuery`]): one per found query and
///   batch, shared by its pairs (`report::query_bioseq::FoundShown`), the query record as NCBI's
///   scope holds its Bioseq.
#[derive(Clone, Debug, PartialEq)]
pub struct ShownBioseq<S = DbSequence> {
    /// The record that the writers write: the holder's viewed by its loaded line (the B-line)
    /// with the subject's Seq-align id ([`ParsedSubject::shown_by`]), or the query's
    /// ([`ParsedSubject::of_record`]).
    pub record: Arc<ParsedSubject>,
    /// Where the writers read the rest: the holder, whose length (B-len) and letters they read,
    /// or the found query's [`FoundQuery`].
    pub source: S,
}

/// The Bioseq of a query that NCBI's scope finds for a reported database sequence (line RG-KB
/// item 12, line RG item X7-2): the query record with its ids (`-parse_deflines`), no
/// Blast-def-line, and its [`FoundQuery`].
pub type FoundBioseq = ShownBioseq<FoundQuery>;

/// What the record writers read of a found query besides its record ([`FoundBioseq`]): the
/// record's length and its tabular view, made once per found query by
/// `FoundBioseq::of_query` (decision XT-X7-2a2-3: the tables borrow these values; X7-2b writes
/// the record by each writer's record code and reads the letters with them).
#[derive(Debug)]
pub struct FoundQuery {
    /// `sseqid`, `sacc` and `saccver` of the record's ids (`ParsedSubject::tabular_ids`).
    tabular: [Vec<u8>; 3],
    /// `sgi`.
    gi: i64,
    /// `sallseqid`, `sallgi` and `sallacc`: the record's ids as one line.
    all_ids: Vec<DeflineIds>,
    /// `slen`: the letters of the whole record.
    length: usize,
    /// `staxid` and `staxids`: of the descriptors of the record's Bioseq
    /// (`report::query_bioseq::QuerySource`; none for a FASTA query's, as a FASTA subject's).
    taxonomy: TabularTaxonomy,
    /// The record's one line in the organism report (outfmt 18): its best id, the title made
    /// from the record's title, no taxid (`ParsedSubject::tax_deflines` of the record, `protein`
    /// for a protein query's), made where the organism report first reads it: a found query that
    /// other reports alone show makes none (line RG item X7-3 b-6b P4: a description line's
    /// title, `FoundShown::note_described`).
    tax_deflines: std::sync::OnceLock<Box<[crate::report::tax_report::TaxDefline]>>,
    /// Whether the record is a protein query's (`tax_deflines`).
    protein: bool,
    /// The letters of the whole record as NCBI's scope holds its Bioseq (residues in upper case,
    /// a FASTA reader's mask lifted), which the rows of a reported pair read in the sequence's
    /// place (line RG item X7-2b, decision XT-X7-2c; empty where the caller has none: a row then
    /// shows the gap character, `row_letters::shown_subject_letter`). The callers give them where
    /// a report reads them (BLASTN: `BlastnOutputFormat::reads_letters`); empty letters allocate
    /// nothing, so a run whose reports read none keeps no allocation per found query (X7-2b P4-2:
    /// one per found query cost every later allocation of a found-heavy run). Unset where the
    /// caller gave none, until it reads them (`FoundBioseq::give_letters`).
    letters: std::sync::OnceLock<Box<[u8]>>,
}

impl FoundBioseq {
    /// The Bioseq of the query record `record` read with `-parse_deflines` (a protein query where
    /// `protein`), or `None` where LOSAT does not write the record's tabular ids as NCBI
    /// (`ParsedSubject::tabular_ids`, `all_tabular_ids`), which the caller refuses; `None` also
    /// for a record without its ids (`record.believed`), which no Seq-align id finds by them
    /// (`FoundShown::note` indexes a span's queries by those ids): the Bioseq of a query found
    /// by its generated id is [`FoundBioseq::of_generated`]'s, its one maker (X7-2b P4-2: a
    /// second maker here cost a copy of every Bioseq made).
    pub(crate) fn of_query(record: QueryRecordRef<'_>, protein: bool) -> Option<Self> {
        let believed = record.believed?;
        let subject = record.bioseq_record(believed)?.with_molecule(protein);
        let tabular = subject.tabular_ids(protein).ok()??;
        let AllTabularIds { ids, failed } = subject.all_tabular_ids(protein).ok()?;
        if failed {
            return None;
        }
        let source = FoundQuery {
            gi: subject.tabular_gi(),
            tax_deflines: std::sync::OnceLock::new(),
            protein,
            tabular,
            all_ids: ids,
            length: record.length,
            taxonomy: record_taxonomy(record),
            letters: bioseq_letters(record.letters),
        };
        Some(ShownBioseq {
            record: Arc::new(subject),
            source,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-507,523-565
    /// The Bioseq of a query record read without `-parse_deflines` (`record.believed` is `None`),
    /// found by its generated id `record.local_id` (`lcl|Query_N`, or a PSSM query's local id),
    /// as NCBI's scope holds it: that local id alone and the record's title, no Blast-def-line.
    /// The tables write it as a `-subject` record of that id (`common::tabular::TabularSubjects::
    /// Records`): `sseqid`, `sacc` and `saccver` the local id (`SetSubjectId` keeps a local id
    /// without `-parse_deflines`), `sall*` the first word of the title (`x_SetSubjectIds`'s
    /// `s_ReplaceLocalId`, `FastaRecord::shown_id`; probe `bp.qid.f6c` of line RG item X7-1:
    /// `Query_1`, `pq`), `sgi` 0, no title (`N/A`), the taxonomy of the Bioseq's descriptors
    /// (`FoundBioseq::taxonomy`); the organism report its one line of that id and the record's
    /// generated title (`TaxDefline::of_record`). `None` where LOSAT does not make the titles of
    /// the query's whole Bioseq (`QueryRecordRef::bioseq_record`), which the caller does not note.
    pub(crate) fn of_generated(record: QueryRecordRef<'_>, protein: bool) -> Option<Self> {
        let bioseq = record.bioseq_record(
            &crate::blastinput::fasta_reader::believed::BelievedIds::new(
                crate::blastinput::fasta_reader::believed::generated_ids(record.local_id),
                crate::report::archive::bioseq::SeqLocStrand::Unknown,
            ),
        )?;
        let id = record.local_id.as_bytes();
        let word = crate::blastinput::fasta_reader::RecordNames {
            local_id: record.local_id,
            title: record.title,
            believed: None,
            seq_loc: None,
            bioseq_ids: None,
        }
        .shown_id();
        let source = FoundQuery {
            tabular: [id.to_vec(), id.to_vec(), id.to_vec()],
            gi: 0,
            all_ids: if word == id {
                Vec::new()
            } else {
                DeflineIds::of_record(word)
            },
            length: record.length,
            taxonomy: record_taxonomy(record),
            tax_deflines: std::sync::OnceLock::from(
                vec![crate::report::tax_report::TaxDefline::of_record(
                    id,
                    record.generated_bioseq_title(protein, false)?,
                    protein,
                )]
                .into_boxed_slice(),
            ),
            protein,
            letters: bioseq_letters(record.letters),
        };
        Some(ShownBioseq {
            record: Arc::new(bioseq.with_molecule(protein)),
            source,
        })
    }

    /// `sseqid`, `sacc` and `saccver`.
    pub fn tabular_ids(&self) -> &[Vec<u8>; 3] {
        &self.source.tabular
    }

    /// `sgi`.
    pub fn gi(&self) -> i64 {
        self.source.gi
    }

    /// The ids of the record's one line (`sallseqid`, `sallgi`, `sallacc`).
    pub fn all_ids(&self) -> &[DeflineIds] {
        &self.source.all_ids
    }

    /// `slen`: the length of the whole query record.
    pub fn length(&self) -> usize {
        self.source.length
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:601-603,654-669
    /// The taxonomy of the tabular fields: the Bioseq has no Blast-def-line, so `x_SetTaxInfo`
    /// and `x_SetTaxInfoAll` read its descriptors (`sequence::GetTaxId`, each source's and
    /// org's taxid): a PSSM query's BioSource or Org-ref gives them; a FASTA query's Bioseq
    /// none (`staxid` 0, `staxids` `N/A`), as a FASTA subject's.
    pub fn taxonomy(&self) -> &TabularTaxonomy {
        &self.source.taxonomy
    }

    /// The record's line in the organism report (outfmt 18).
    pub fn tax_deflines(&self) -> &[crate::report::tax_report::TaxDefline] {
        self.source.tax_deflines.get_or_init(|| {
            self.record
                .tax_deflines(self.source.protein)
                .into_boxed_slice()
        })
    }

    /// The letters of the whole record as the rows read them in the sequence's place (upper
    /// case; [`crate::report::row_letters::shown_subject_row`] past their end).
    pub fn letters(&self) -> &[u8] {
        (self.source.letters.get()).map_or(&[][..], |letters| &letters[..])
    }

    /// Whether the caller gave none of the record's letters (`letters`), which it can still give
    /// ([`FoundBioseq::give_letters`]).
    pub(crate) fn lacks_letters(&self) -> bool {
        self.source.length > 0 && self.source.letters.get().is_none()
    }

    /// The whole record's letters `letters` of a Bioseq made without them
    /// ([`FoundBioseq::lacks_letters`]), which its caller read again for the rows of a report.
    pub(crate) fn give_letters(&self, letters: &[u8]) {
        debug_assert_eq!(letters.len(), self.source.length);
        let _ = self.source.letters.set(upper_case(letters));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:86-95
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:251-258
    /// Whether the Bioseq is a protein (`Seq-inst.mol`, which `CAlnMixSeq::m_IsAA` reads in the
    /// query-anchored formats): the program's queries' molecule, which BLAST's query reader
    /// (`CCustomizedFastaReader::AssignMolType`, its length threshold the largest) sets after the
    /// letters are read, whatever molecule an accession of the record's ids names
    /// (`BelievedIds::named_molecule` only chooses the alphabet that reads the letters: a TBLASTN
    /// query with an `NM_` accession is a protein Bioseq of its nucleotide letters). The record
    /// holds it ([`ParsedSubject::with_molecule`], set by both makers), the one store that its
    /// title, the description and heading checks and the rows read
    /// ([`ParsedSubject::bioseq_protein`]); the database's molecule given here is never read.
    pub fn protein(&self) -> bool {
        self.record.bioseq_protein(false)
    }
}

/// The taxonomy of the descriptors of the query record `record`'s Bioseq
/// (`FoundBioseq::taxonomy`): none without them.
fn record_taxonomy(record: QueryRecordRef<'_>) -> TabularTaxonomy {
    record
        .source
        .map(|read| read.source.taxonomy.clone())
        .unwrap_or_default()
}

/// The letters of a query record's Bioseq from the record's letters `letters` as the FASTA reader
/// keeps them (lower case where a mask covers them): NCBI's reader keeps the mask apart and the
/// Bioseq holds the residues in upper case (`fasta.cpp:945-949`). One allocation of the letters'
/// length; for no letters none, and they are unset.
fn bioseq_letters(letters: &[u8]) -> std::sync::OnceLock<Box<[u8]>> {
    match letters {
        [] => std::sync::OnceLock::new(),
        letters => std::sync::OnceLock::from(upper_case(letters)),
    }
}

/// `letters` in upper case.
fn upper_case(letters: &[u8]) -> Box<[u8]> {
    letters.iter().map(u8::to_ascii_uppercase).collect()
}

impl ShownBioseq {
    /// The Bioseq of the holder whose record is `holder_record` (its own record as the reports
    /// read it, of sequence `holder`), loaded by its line `line`, for the Seq-align id of the
    /// subject `subject` (its own record). `Err` as [`ParsedSubject::shown_by`]'s.
    pub fn new(
        holder_record: &ParsedSubject,
        holder: DbSequence,
        line: usize,
        subject: &ParsedSubject,
    ) -> Result<Self, String> {
        let record = ParsedSubject::shown_by(holder_record, line, subject)?;
        Ok(Self {
            record: Arc::new(record),
            source: holder,
        })
    }

    /// The record of the empty handle of `subject` (the sequence `sequence`), for whose Seq-align
    /// id the loader holds the blob of `holder` ([`ParsedSubject::emptied_by`]; `length`: of the
    /// lookup's sequence).
    pub fn empty(
        subject: &ParsedSubject,
        sequence: DbSequence,
        (holder, length): (DbSequence, usize),
    ) -> Self {
        Self {
            record: Arc::new(subject.emptied_by(holder, length)),
            source: sequence,
        }
    }

    /// This Bioseq whose description line (outfmt 0 to 4) writes the title of the holder's line
    /// `line` ([`ParsedSubject::described_by`]). `Err` as that function's.
    pub fn described_by(self, line: usize) -> Result<Self, String> {
        let record = Arc::unwrap_or_clone(self.record).described_by(line)?;
        Ok(Self {
            record: Arc::new(record),
            source: self.source,
        })
    }

    /// The ordinal id of the holder, by which the program reads its letters and length.
    pub(crate) fn ordinal(&self) -> u32 {
        self.source.ordinal()
    }
}

/// What the record writers of a program read for one reported subject with parsed Seq-ids, the
/// one carrier of every program: the subject's own record, its loads' answer and its own letters
/// and length, or where its places give a holder ([`ShownBioseq`], made by
/// `algorithm::common::database::ShownHolders::shown`) the holder's record, loaded, with the
/// holder's letters and length (read by [`Written::ordinal`] from the program's letter table;
/// BLASTN's and BLASTP's rows then pass the holder's end through
/// [`crate::report::row_letters::shown_subject_row`]). Each program puts it in the subject's place
/// of its reported subjects and checks it as the subject's own
/// (`algorithm::common::database::check_reported_parsed`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Written<'s> {
    /// The record that the writers write.
    pub(crate) record: &'s Arc<ParsedSubject>,
    /// The ordinal id of the sequence whose letters and length the writers read.
    pub(crate) ordinal: u32,
    /// What the reports do at the subject's `Hit`: the holder's Bioseq is loaded.
    pub(crate) load: HitLoad,
    /// Whether the record is a holder's.
    pub(crate) held: bool,
}

impl<'s> Written<'s> {
    /// What the writers read for the subject `ordinal` with the record `subject`, whose holder
    /// they write where `shown` is given; `load`, the subject's own loads' answer.
    pub(crate) fn of(
        shown: Option<&'s ShownBioseq>,
        (ordinal, subject): (u32, &'s Arc<ParsedSubject>),
        load: impl FnOnce() -> HitLoad,
    ) -> Self {
        match shown {
            Some(bioseq) => Self {
                record: &bioseq.record,
                ordinal: bioseq.ordinal(),
                load: HitLoad::Loaded,
                held: true,
            },
            None => Self {
                record: subject,
                ordinal,
                load: load(),
                held: false,
            },
        }
    }

    /// Whether a query's scope finds the written sequence's Seq-align id, of `seen` (whether it
    /// finds the subject's): never for a holder, which `ShownHolders::shown` does not give where
    /// a query's scope finds the subject's id (the query's record is written) and refuses where
    /// one finds the holder's.
    pub(crate) fn seen_by_scope(&self, seen: bool) -> bool {
        seen && !self.held
    }
}
