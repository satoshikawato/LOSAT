//! NCBI `CDeflineGenerator::GenerateDefline` for FASTA, BLAST database, and full ASN.1 Bioseq
//! records, and `CShowBlastDefline::GetSeqIdList` tabular subject IDs.
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4107
//!
//! All callers (search reports, `blastdbcmd`, and `makeblastdb -input_type asn1_txt|asn1_bin`)
//! route through [`generate_defline_core`], the single owner of `CDeflineGenerator` (or
//! [`generate_defline_titles`], its steps for both flags of one input in one pass).
//! For some titles of commas, semicolons, tildes and spaces, NCBI's `x_CleanAndCompress` lets
//! its count of the remaining letters wrap and reads past the end of the string (and crashes);
//! `clean_and_compress` stops at the end of the string there (approved exception 2 of
//! PD-LOSAT-NCBI-DEFECTS).

pub(crate) mod autodef;
pub(crate) mod flags;
mod html;
mod prefix_suffix;
pub(crate) mod titles;

use std::borrow::Cow;

use crate::seqid::accguide::{
    identify_accession, parse_flags, SeqIdWarning, CHROMOSOME, CON, DIVISION_MASK, F_MASTER, F_NUC,
    F_PREDICTED, F_PROT, MRNA, NCRNA, SEQID_REFSEQ, TSA, UNIQUE, WGS,
};
use crate::seqid::model::{ObjectId, ParsedSeqId, PatentNumber};

use flags::{mol_info, DeflineFeatures, DeflineInput};
use html::{
    clean_and_compress, contains_bytes, html_decode, trim_end_of, trim_leading_spaces, Narrow,
};
#[cfg(test)]
use prefix_suffix::adjust_protein_title_suffix;
use prefix_suffix::{adjust_protein_title_suffix_full, set_prefix, set_suffix, TPA_PREFIXES};
use titles::{
    organelle_name, set_title_from_biosrc, set_title_from_gpipe, set_title_from_map,
    set_title_from_nc, set_title_from_nm, set_title_from_nr, set_title_from_patent,
    set_title_from_pdb, set_title_from_protein, set_title_from_seg_seq, set_title_from_wgs,
};

/// The title that NCBI generates for a protein record without one.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2508-2509
const UNNAMED_PROTEIN_PRODUCT: &[u8] = b"unnamed protein product";

/// `GenerateDefline` threw: `NStr::HtmlDecode` could not guess the encoding of the title
/// (`CUtf8::GuessEncoding` gave `eEncoding_Unknown`: a title that is not UTF-8 with one of
/// the bytes 0x81, 0x8D, 0x8F, 0x90 and 0x9D).
///
/// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:4528-4534
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct UnknownEncoding;

/// A title made by `generate_defline`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Defline {
    /// The bytes NCBI writes.
    pub text: Vec<u8>,
    /// Whether NCBI's `x_CleanAndCompress` reads past the end of the title (NCBI crashes
    /// there; `text` stops at the end of the string).
    pub reads_past_end: bool,
}

/// `CDeflineGenerator::GenerateDefline` of a whole Bioseq of a request (an archive's `-subject`
/// or query Bioseq: its Seq-ids, its own descriptors and its `inst`;
/// `writedb::asn_source::lone_bioseq_titles`), for the alignment heading (flags 0) and
/// for the description table (`fLeavePrefixSuffix`). A record from FASTA is such a Bioseq with a
/// title descriptor alone, whose titles `generate_defline` makes.
///
/// One allocation holds both (`packed`): the heading's text, the description's where it is not
/// the heading's (one text where both flags give the same title), the heading's length and the
/// flags of each title (`UNKNOWN`, `PAST_END`, `SHARED`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BioseqTitles {
    packed: Box<[u8]>,
}

/// A title's flag in `BioseqTitles::packed` (the heading's in bits 0-1, the description's in
/// bits 2-3): `UnknownEncoding`.
const UNKNOWN: u8 = 1;
/// A title's flag in `BioseqTitles::packed`: `Defline::reads_past_end`.
const PAST_END: u8 = 2;
/// The flag of `BioseqTitles::packed` where the description is the heading.
const SHARED: u8 = 16;
/// The bytes of the heading's length in `BioseqTitles::packed`.
const LENGTH: usize = std::mem::size_of::<usize>();

/// A title of `BioseqTitles` (`BioseqTitles::title`), borrowed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeflineText<'a> {
    /// The bytes NCBI writes (`Defline::text`).
    pub text: &'a [u8],
    /// `Defline::reads_past_end`.
    pub reads_past_end: bool,
}

impl BioseqTitles {
    /// The titles made with the flags 0 (`heading`) and `fLeavePrefixSuffix` (`description`).
    pub fn new(
        heading: Result<Defline, UnknownEncoding>,
        description: Result<Defline, UnknownEncoding>,
    ) -> Self {
        let shared = heading == description;
        Self::pack(&heading, (!shared).then_some(&description))
    }

    /// The titles where both flags give `title`.
    fn one(title: &Result<Defline, UnknownEncoding>) -> Self {
        Self::pack(title, None)
    }

    /// `packed` of the heading `heading` and the description `description` (`None` where it
    /// is the heading).
    fn pack(
        heading: &Result<Defline, UnknownEncoding>,
        description: Option<&Result<Defline, UnknownEncoding>>,
    ) -> Self {
        fn text(title: &Result<Defline, UnknownEncoding>) -> &[u8] {
            match title {
                Ok(defline) => &defline.text,
                Err(UnknownEncoding) => &[],
            }
        }
        fn flags(title: &Result<Defline, UnknownEncoding>) -> u8 {
            match title {
                Ok(defline) if defline.reads_past_end => PAST_END,
                Ok(_) => 0,
                Err(UnknownEncoding) => UNKNOWN,
            }
        }
        let (headed, described) = (text(heading), description.map_or(&[][..], text));
        let mut packed = Vec::with_capacity(headed.len() + described.len() + LENGTH + 1);
        packed.extend_from_slice(headed);
        packed.extend_from_slice(described);
        packed.extend_from_slice(&headed.len().to_ne_bytes());
        packed.push(flags(heading) | description.map_or(SHARED, |title| flags(title) << 2));
        BioseqTitles {
            packed: packed.into_boxed_slice(),
        }
    }

    /// Where the title for `leave_prefix_suffix` lies in `packed`, and its flags.
    fn slot(&self, leave_prefix_suffix: bool) -> (std::ops::Range<usize>, u8) {
        let end = self.packed.len() - LENGTH - 1;
        let mut length = [0; LENGTH];
        length.copy_from_slice(&self.packed[end..end + LENGTH]);
        let headed = usize::from_ne_bytes(length);
        let flags = self.packed[end + LENGTH];
        if leave_prefix_suffix && flags & SHARED == 0 {
            (headed..end, flags >> 2)
        } else {
            (0..headed, flags)
        }
    }

    /// The title for the alignment heading (`leave_prefix_suffix` false) or for the description
    /// table (true), as `generate_defline` gives a record's, borrowed.
    pub fn title(&self, leave_prefix_suffix: bool) -> Result<DeflineText<'_>, UnknownEncoding> {
        let (at, flags) = self.slot(leave_prefix_suffix);
        if flags & UNKNOWN != 0 {
            return Err(UnknownEncoding);
        }
        Ok(DeflineText {
            text: &self.packed[at],
            reads_past_end: flags & PAST_END != 0,
        })
    }

    /// `title`, copied.
    pub fn get(&self, leave_prefix_suffix: bool) -> Result<Defline, UnknownEncoding> {
        self.title(leave_prefix_suffix).map(|title| Defline {
            text: title.text.to_vec(),
            reads_past_end: title.reads_past_end,
        })
    }

    /// `title`, in the allocation of the titles (no copy where it is the heading). Where the
    /// other flag's title is stored too, the allocation shrinks to the title (in place), so that
    /// a reader that keeps it holds no byte of the other; where both flags share the text, only
    /// the length and the flags (`LENGTH` + 1 bytes) follow it, fewer than a block can give back
    /// (glibc's `realloc` keeps a remainder under 32 bytes in the block).
    pub fn into_title(self, leave_prefix_suffix: bool) -> Result<Defline, UnknownEncoding> {
        let reads_past_end = self.title(leave_prefix_suffix)?.reads_past_end;
        let (at, _) = self.slot(leave_prefix_suffix);
        let shared = self.packed[self.packed.len() - 1] & SHARED != 0;
        let mut text = self.packed.into_vec();
        text.truncate(at.end);
        text.drain(..at.start);
        if !shared {
            text.shrink_to_fit();
        }
        Ok(Defline {
            text,
            reads_past_end,
        })
    }

    /// Whether NCBI's `x_CleanAndCompress` reads past the end of either title (`Defline`).
    pub fn reads_past_end(&self) -> bool {
        [false, true].into_iter().any(|leave_prefix_suffix| {
            self.title(leave_prefix_suffix)
                .is_ok_and(|title| title.reads_past_end)
        })
    }
}

/// `CDeflineGenerator::GenerateDefline` of a record from FASTA with the title `title`: for the
/// alignment heading (`leave_prefix_suffix` false, flags 0) or for the description table (true,
/// `fLeavePrefixSuffix`), of a protein or a nucleotide record.
pub fn generate_defline(
    title: &[u8],
    protein: bool,
    leave_prefix_suffix: bool,
) -> Result<Defline, UnknownEncoding> {
    generate_bioseq_defline(title, protein, leave_prefix_suffix, &BioseqFacts::default())
}

/// What `CDeflineGenerator::x_SetFlags` takes from the Seq-ids and source of a database Bioseq
/// (none for a record read from FASTA, whose id is local).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:745-829,1004-1011,1264-1274
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BioseqFacts {
    /// `m_ThirdParty`: a `tpg`, `tpe` or `tpd` id (the prefix `TPA: `).
    pub third_party: bool,
    /// `m_IsNC` or `m_IsNR`: an accession of a RefSeq chromosome or ncRNA.
    pub refseq_chromosome_or_ncrna: bool,
    /// `m_IsNM`: an accession of a RefSeq mRNA (`NM_`, `XM_`).
    pub refseq_mrna: bool,
    /// `m_IsNZ`: an accession of a RefSeq contig (`NT_`, `NZ_...`).
    pub refseq_contig: bool,
    /// `m_IsWP`: an accession of a RefSeq unique protein (`WP_...`).
    pub refseq_unique_prot: bool,
    /// `m_IsPDB`, `m_PDBChainID` and `m_PDBChain`: whether a `pdb` id was seen and its chain.
    pub pdb: Option<(Vec<u8>, i32)>,
    /// `m_IsPatent`, `m_PatentSequence`, `m_PatentCountry` and `m_PatentNumber`.
    pub patent: Option<(i32, Vec<u8>, Vec<u8>)>,
    /// `m_Taxname`: the scientific name of the Bioseq's first source, `None` without a source
    /// or a name (never empty).
    pub taxname: Option<std::sync::Arc<[u8]>>,
    /// `m_Source` is set: some definition line has a positive taxid, with or without a name.
    pub has_source: bool,
    /// `m_LocalAnnotsOnly` (`fLocalAnnotsOnly`, set by blastdbcmd's `CFastaOstream` with
    /// `fNoExpensiveOps`): an empty protein title is not `unnamed protein product`.
    pub local_annots_only: bool,
    /// The descriptors of a Bioseq that holds them (a PSSM's query Bioseq: [`Descriptors`]),
    /// which `x_SetFlags` reads in place of `taxname` and `has_source`; `None` for a record read
    /// from FASTA or a database sequence, whose Bioseq has none beyond its title and source.
    pub descriptors: Option<Descriptors>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:840-1150
/// The descriptors of a query Bioseq read from ASN.1 (a PSSM's query of `-in_pssm`) in their
/// order, each a `Seqdesc` value (a title as its string, a descriptor stated as `NULL` as
/// `Value::Null`), from which `CDeflineGenerator` takes its flags, its title and the name and
/// organelle of its first source (`writedb::asn_defline::scan_descriptors_into`, the port that
/// makeblastdb's titles of ASN.1 input use). Shared, not copied, by each title made of it.
///
/// The other maker of the titles of a Bioseq read from ASN.1 is
/// `writedb::asn_source::lone_bioseq_titles`, of a Bioseq of a blast_formatter request: the same
/// NCBI call (`GenerateDefline` of a Bioseq that its scope holds as a Seq-entry of its own, with
/// the flags 0 and `fLeavePrefixSuffix`) of a wider input, the generic value of the whole Bioseq,
/// from which it takes every Seq-id flag of `x_SetFlags`, the `inst` and, where they can answer
/// the titles, makeblastdb's feature index. The PSSM reader keeps the query Bioseq typed
/// (`report::serial::pssm::PssmQuery`), not as that value, so these titles take the Seq-id
/// flags of `BioseqFacts` (`bioseq_facts`: no general id, no WGS or TSA master), no `inst` (a
/// PSSM's searched query is a raw protein, NCBI's query set-up stops at any other, and no `inst`
/// flag changes a raw protein's title) and no annotations
/// (`pssm_search::in_pssm::defline_reads_annot`).
#[derive(Clone, Debug)]
pub struct Descriptors(pub std::sync::Arc<[crate::report::serial::asn_types::Value]>);

impl PartialEq for Descriptors {
    fn eq(&self, other: &Self) -> bool {
        std::sync::Arc::ptr_eq(&self.0, &other.0) || self.0 == other.0
    }
}

impl Eq for Descriptors {}

/// The name of the organism of a database sequence's first source (`BioseqFacts::taxname`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub enum SourceTaxname {
    #[default]
    Unnamed,
    Named(std::sync::Arc<[u8]>),
    Undecodable {
        name: std::sync::Arc<[u8]>,
        seq_id: std::sync::Arc<[u8]>,
    },
    Nameless,
    Refused(&'static str),
    /// A lookup of the taxid that reads a record of an empty `taxdb.btd`
    /// (`seqdb::SeqDbError::TaxdbNullMap`, kept as [`NullMappedLookup`]): NCBI BLAST+ maps the
    /// file as a null pointer and crashes at the sequence's load, before any title is made. LOSAT's
    /// refusal where a report shows the title is the load's, in its words, and fails the query
    /// batch whose report shows the title (`common::database::null_mapped_refusal`,
    /// `common::database::batch_loads_error`; lines DBID rf-1 and rf-2).
    NullMapped(NullMappedLookup),
    /// A query Bioseq read from ASN.1 that NCBI's scope finds for a database sequence (a PSSM's
    /// query of `-in_pssm`, `report::query_bioseq::QuerySource`): its descriptors, from which
    /// `GenerateDefline` takes the name of its first source and the rest of its flags
    /// (`BioseqFacts::descriptors`); no name here.
    Described(Descriptors),
}

/// The lookup of a [`SourceTaxname::NullMapped`] source: the empty `taxdb.btd` that it reads and
/// the reader's words of the record (`seqdb::SeqDbError::TaxdbNullMap`), from which LOSAT's
/// refusal of the title is the refusal of the sequence's load
/// (`common::database::null_mapped_refusal`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NullMappedLookup {
    /// The path of the empty `taxdb.btd`.
    pub path: std::sync::Arc<std::path::Path>,
    /// The reader's words of the record that the lookup reads.
    pub message: std::sync::Arc<str>,
}

/// What a database sequence whose source is [`SourceTaxname::NullMapped`] has, after "database
/// sequence N has", for the readers of a source that make such words after the reports' loads
/// (`report::tax_report`, the tabular words of `report::db_subject`): never shown, as the load
/// of the sequence, which every report that shows a title made from its source makes first, is
/// refused before (`common::database::null_mapped_refusal`).
pub const NULL_MAPPED_SOURCE: &str = "a taxid whose lookup reads a record of an empty taxdb.btd (NCBI BLAST+ 2.17.0 maps the file as a null pointer and crashes at the sequence's load)";

/// `SourceTaxname::Unnamed`, for a subject without a source.
pub static UNNAMED_SOURCE: SourceTaxname = SourceTaxname::Unnamed;

impl SourceTaxname {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1165-1169
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1271-1273
    pub fn of_names(names: &crate::seqdb::taxdb::SourceNames) -> SourceTaxname {
        match names.taxname() {
            Some(name) => SourceTaxname::Named(std::sync::Arc::clone(name)),
            None => SourceTaxname::Unnamed,
        }
    }

    pub fn name(&self) -> Result<Option<std::sync::Arc<[u8]>>, &'static str> {
        match self {
            SourceTaxname::Unnamed | SourceTaxname::Nameless | SourceTaxname::Described(_) => {
                Ok(None)
            }
            SourceTaxname::Named(name) | SourceTaxname::Undecodable { name, .. } => {
                Ok(Some(std::sync::Arc::clone(name)))
            }
            SourceTaxname::Refused(reason) => Err(reason),
            SourceTaxname::NullMapped(_) => Err(NULL_MAPPED_SOURCE),
        }
    }

    /// The descriptors of a [`SourceTaxname::Described`] Bioseq.
    pub fn descriptors(&self) -> Option<&Descriptors> {
        match self {
            SourceTaxname::Described(descriptors) => Some(descriptors),
            _ => None,
        }
    }

    /// The lookup of a [`SourceTaxname::NullMapped`] source, whose refusal is the load's.
    pub fn null_mapped(&self) -> Option<&NullMappedLookup> {
        match self {
            SourceTaxname::NullMapped(lookup) => Some(lookup),
            _ => None,
        }
    }

    pub fn has_source(&self) -> bool {
        matches!(
            self,
            SourceTaxname::Named(_) | SourceTaxname::Undecodable { .. } | SourceTaxname::Nameless
        )
    }

    pub fn of_stored(self, seq_id: impl FnOnce() -> Vec<u8>) -> SourceTaxname {
        match self {
            SourceTaxname::Named(name)
                if generate_bioseq_defline(
                    b"",
                    false,
                    true,
                    &BioseqFacts::of_source(Some(std::sync::Arc::clone(&name))),
                )
                .is_err() =>
            {
                SourceTaxname::Undecodable {
                    name,
                    seq_id: std::sync::Arc::from(seq_id()),
                }
            }
            source => source,
        }
    }

    pub fn undecodable_id(&self) -> Option<&[u8]> {
        match self {
            SourceTaxname::Undecodable { seq_id, .. } => Some(seq_id),
            _ => None,
        }
    }
}

/// Seq-id classification shared between lightweight `BioseqFacts` and full ASN.1 `DeflineInput`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:745-838
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct FullSeqIdFlags<'a> {
    pub(crate) is_nc: bool,
    pub(crate) is_nm: bool,
    pub(crate) is_nr: bool,
    pub(crate) is_nz: bool,
    pub(crate) is_wp: bool,
    pub(crate) third_party: bool,
    pub(crate) wgs_master: bool,
    pub(crate) tsa_master: bool,
    pub(crate) general_str: &'a [u8],
    pub(crate) general_id: i32,
    pub(crate) is_pdb: bool,
    pub(crate) pdb_chain_id: &'a [u8],
    pub(crate) pdb_chain: i32,
    pub(crate) is_patent: bool,
    pub(crate) patent_sequence: i32,
    pub(crate) patent_country: &'a [u8],
    pub(crate) patent_number: &'a [u8],
}

/// Classifies all Seq-ids of a Bioseq in NCBI's exact order, posting `IdentifyAccession` warnings.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:745-838
pub(crate) fn classify_seq_ids_full<'a>(
    ids: &'a [ParsedSeqId],
    is_virtual: bool,
    on_warning: &mut dyn FnMut(SeqIdWarning),
) -> FullSeqIdFlags<'a> {
    let mut out = FullSeqIdFlags::default();
    for id in ids {
        match id {
            ParsedSeqId::Tpg(text)
            | ParsedSeqId::Tpe(text)
            | ParsedSeqId::Tpd(text)
            | ParsedSeqId::Other(text)
            | ParsedSeqId::Genbank(text)
            | ParsedSeqId::Embl(text)
            | ParsedSeqId::Ddbj(text) => {
                if matches!(
                    id,
                    ParsedSeqId::Tpg(_) | ParsedSeqId::Tpe(_) | ParsedSeqId::Tpd(_)
                ) {
                    out.third_party = true;
                }
                if let Some(acc) = text.accession.as_deref() {
                    let info = identify_accession(acc, parse_flags::DEFAULT, on_warning);
                    let div = info & DIVISION_MASK;
                    if div == WGS {
                        if (info & F_MASTER) != 0 {
                            out.wgs_master = true;
                        }
                    } else if div == TSA {
                        if (info & F_MASTER) != 0 && is_virtual {
                            out.tsa_master = true;
                        }
                    } else if info == (SEQID_REFSEQ | CHROMOSOME | F_NUC) {
                        out.is_nc = true;
                    } else if info == (SEQID_REFSEQ | MRNA | F_NUC)
                        || info == (SEQID_REFSEQ | MRNA | F_NUC | F_PREDICTED)
                    {
                        out.is_nm = true;
                    } else if info == (SEQID_REFSEQ | NCRNA | F_NUC) {
                        out.is_nr = true;
                    } else if info == (SEQID_REFSEQ | CON | F_NUC) {
                        out.is_nz = true;
                    } else if info == (SEQID_REFSEQ | UNIQUE | F_PROT) {
                        out.is_wp = true;
                    }
                }
            }
            ParsedSeqId::General(dbtag) => {
                if !flags::is_skippable_db(&dbtag.db) {
                    match &dbtag.tag {
                        ObjectId::Str(s) => out.general_str = s,
                        ObjectId::Id(n) => out.general_id = *n,
                    }
                }
            }
            ParsedSeqId::Pdb(pdb) => {
                out.is_pdb = true;
                if let Some(chain_id) = &pdb.chain_id {
                    out.pdb_chain_id = chain_id;
                } else if let Some(chain) = pdb.chain {
                    out.pdb_chain = chain;
                }
            }
            ParsedSeqId::Patent(patent) => {
                out.is_patent = true;
                out.patent_sequence = patent.seqid;
                out.patent_country = &patent.cit.country;
                out.patent_number = match &patent.cit.id {
                    PatentNumber::Number(n) | PatentNumber::AppNumber(n) => n,
                };
            }
            _ => {}
        }
    }
    out
}

impl BioseqFacts {
    pub fn of_source(taxname: Option<std::sync::Arc<[u8]>>) -> Self {
        Self {
            has_source: taxname.is_some(),
            taxname,
            ..Self::default()
        }
    }

    fn to_defline_input<'a>(
        &'a self,
        title: &'a [u8],
        protein: bool,
        leave_prefix_suffix: bool,
    ) -> DeflineInput<'a> {
        let (is_pdb, pdb_chain_id, pdb_chain) = match &self.pdb {
            Some((chain_id, chain)) => (true, chain_id.as_slice(), *chain),
            None => (false, &[][..], 0),
        };
        let (is_patent, patent_sequence, patent_country, patent_number) = match &self.patent {
            Some((seq, country, num)) => (true, *seq, country.as_slice(), num.as_slice()),
            None => (false, 0, &[][..], &[][..]),
        };
        let mut inp = DeflineInput {
            leave_prefix_suffix,
            local_annots_only: self.local_annots_only,
            is_aa: protein,
            is_na: !protein,
            is_nc: self.refseq_chromosome_or_ncrna,
            is_nm: self.refseq_mrna,
            is_nz: self.refseq_contig,
            is_wp: self.refseq_unique_prot,
            third_party: self.third_party,
            main_title: title,
            is_pdb,
            pdb_chain_id,
            pdb_chain,
            use_pdb_compound_for_defline: is_pdb,
            is_patent,
            patent_sequence,
            patent_country,
            patent_number,
            has_source: self.has_source,
            taxname: self.taxname.as_deref().unwrap_or_default(),
            ..DeflineInput::default()
        };
        if let Some(Descriptors(descriptors)) = &self.descriptors {
            // A descriptor stated as `NULL` stops NCBI's query set-up before any title is made
            // (`pssm_search::in_pssm`), so the walk's stop there is never reached here.
            if let Ok(has_autodef) =
                crate::writedb::asn_defline::scan_descriptors_into(descriptors, &[], true, &mut inp)
            {
                inp.has_autodef = has_autodef;
            }
            inp.use_pdb_compound_for_defline =
                flags::compute_use_pdb_compound(inp.is_pdb, inp.is_na, inp.length, inp.comment);
        }
        inp
    }
}

/// `BioseqFacts` of the Seq-ids `ids` of a Bioseq, posting any `CSeq_id::IdentifyAccession`
/// warnings through `on_warning`.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:745-832
pub(crate) fn bioseq_facts_with_warn(
    ids: &[ParsedSeqId],
    on_warning: &mut dyn FnMut(SeqIdWarning),
) -> BioseqFacts {
    let full = classify_seq_ids_full(ids, false, on_warning);
    BioseqFacts {
        third_party: full.third_party,
        refseq_chromosome_or_ncrna: full.is_nc || full.is_nr,
        refseq_mrna: full.is_nm,
        refseq_contig: full.is_nz,
        refseq_unique_prot: full.is_wp,
        pdb: full
            .is_pdb
            .then(|| (full.pdb_chain_id.to_vec(), full.pdb_chain)),
        patent: full.is_patent.then(|| {
            (
                full.patent_sequence,
                full.patent_country.to_vec(),
                full.patent_number.to_vec(),
            )
        }),
        taxname: None,
        has_source: false,
        local_annots_only: false,
        descriptors: None,
    }
}

/// `BioseqFacts` of the Seq-ids `ids` of a Bioseq, discarding accession-guide warnings.
pub(crate) fn bioseq_facts(ids: &[ParsedSeqId]) -> BioseqFacts {
    bioseq_facts_with_warn(ids, &mut |_| {})
}

/// Builds the empty-title fallback via `x_SetBioSrc` and the specialized RefSeq/protein/seg/WGS/
/// map/GPipe/BioSrc title generators, returning `(main_title, organelle, multispecies, append_complete)`.
fn build_empty_source_title(
    inp: &DeflineInput<'_>,
    feats: Option<&dyn DeflineFeatures>,
) -> (Vec<u8>, &'static [u8], bool, bool) {
    let organelle = organelle_name(inp);
    let multispecies = inp.multispecies_from_source;
    let has_clone = inp.has_clone || feats.is_some_and(DeflineFeatures::has_biosrc_clone_feature);

    let mut main_title = if inp.is_nc {
        set_title_from_nc(inp, organelle)
    } else if inp.is_nm && !inp.local_annots_only {
        set_title_from_nm(inp, feats)
    } else if inp.is_nr {
        set_title_from_nr(inp, feats)
    } else if inp.is_aa {
        set_title_from_protein(inp, feats)
    } else if inp.is_seg && !inp.is_est_sts_gss {
        set_title_from_seg_seq(inp, feats)
    } else if inp.is_tsa || (inp.is_wgs && !inp.wgs_master) || (inp.is_tls && !inp.tls_master) {
        set_title_from_wgs(inp, has_clone)
    } else if inp.is_map {
        set_title_from_map(inp)
    } else {
        Vec::new()
    };

    if main_title.is_empty() && inp.gpipe_mode {
        main_title = set_title_from_gpipe(inp, organelle, has_clone);
    }

    let mut append_complete = false;
    if main_title.is_empty() {
        main_title = set_title_from_biosrc(inp, organelle, has_clone);
        if inp.mi_completeness == mol_info::COMPLETENESS_COMPLETE && !main_title.is_empty() {
            append_complete = true;
        }
    }
    (main_title, organelle, multispecies, append_complete)
}

/// What `GenerateDefline` reads after its main title of how that title was made: the organelle
/// and multispecies of a title made of the source, whether the title is capitalized, and whether
/// `x_SetSuffix` appends `complete` of a complete source title.
#[derive(Clone, Copy)]
struct TitleFacts {
    organelle: &'static [u8],
    multispecies: bool,
    capitalize: bool,
    append_complete: bool,
}

/// The main title of `GenerateDefline` before its TPA prefixes are removed
/// (`remove_tpa_prefixes`) and before `NStr::HtmlDecode`.
struct MainTitle<'a> {
    text: Cow<'a, [u8]>,
    facts: TitleFacts,
    /// Whether the flags 0 adjust the organism suffix of the title (`x_AdjustProteinTitleSuffix`
    /// of a protein's title that is not empty), which `fLeavePrefixSuffix` leaves.
    protein_suffix: bool,
}

/// Builds the main title with the flag `fLeavePrefixSuffix` `leave_prefix_suffix` (not
/// `inp.leave_prefix_suffix`), up to its TPA prefixes (`remove_tpa_prefixes`). The title stays
/// borrowed from `inp.main_title` unless a step adds bytes to it.
fn build_main_title_before_prefixes<'a>(
    inp: &DeflineInput<'a>,
    feats: Option<&dyn DeflineFeatures>,
    leave_prefix_suffix: bool,
) -> MainTitle<'a> {
    let mut capitalize = true;
    let mut append_complete = false;
    let mut main_title = if inp.reconstruct {
        Cow::Borrowed(&[][..])
    } else {
        let mut t = Cow::Borrowed(inp.main_title);
        trim_end_of(&mut t, b".,;~ ");
        if !t.is_empty() {
            capitalize = false;
        }
        t
    };

    let protein_suffix = inp.is_aa && !main_title.is_empty();
    if protein_suffix && !leave_prefix_suffix {
        adjust_protein_title_suffix_full(&mut main_title, inp, feats);
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3974-3991
    if inp.has_autodef && main_title.is_empty() && inp.is_na && !inp.is_tls && !inp.is_nz {
        if let Some(title) = feats.and_then(DeflineFeatures::autodef_title) {
            main_title = Cow::Owned(title);
            trim_end_of(&mut main_title, b".,;~ ");
        }
    }

    let mut organelle: &'static [u8] = b"";
    let mut multispecies = false;

    if main_title.is_empty() {
        if inp.is_pdb {
            main_title = Cow::Owned(set_title_from_pdb(inp));
        } else if inp.is_patent {
            main_title = Cow::Owned(set_title_from_patent(inp));
        }

        if main_title.is_empty() {
            let title;
            (title, organelle, multispecies, append_complete) =
                build_empty_source_title(inp, feats);
            main_title = Cow::Owned(title);
        }
    }
    MainTitle {
        text: main_title,
        facts: TitleFacts {
            organelle,
            multispecies,
            capitalize,
            append_complete,
        },
        protein_suffix,
    }
}

/// Removes the TPA prefixes of the main title `main_title` with the flags 0 (none with
/// `fLeavePrefixSuffix`, `leave_prefix_suffix`), then its leading spaces.
fn remove_tpa_prefixes(main_title: &mut Cow<'_, [u8]>, leave_prefix_suffix: bool) {
    // Every prefix starts with `M`, `T` or `U` (ASCII case aside): a title that does not removes
    // none, and the loop would not change it.
    if !leave_prefix_suffix
        && matches!(
            main_title.first().map(u8::to_ascii_uppercase),
            Some(b'M' | b'T' | b'U')
        )
    {
        for prefix in TPA_PREFIXES {
            if main_title.len() >= prefix.len()
                && main_title[..prefix.len()].eq_ignore_ascii_case(prefix.as_bytes())
            {
                let len = main_title.len();
                main_title.keep(prefix.len(), len);
                trim_leading_spaces(main_title);
            }
        }
    }
    trim_leading_spaces(main_title);
}

/// Builds the main title prior to `NStr::HtmlDecode` with the flag `inp.leave_prefix_suffix`
/// (`build_main_title_before_prefixes`, `remove_tpa_prefixes`).
fn build_main_title_before_decoding<'a>(
    inp: &DeflineInput<'a>,
    feats: Option<&dyn DeflineFeatures>,
) -> MainTitle<'a> {
    let mut title = build_main_title_before_prefixes(inp, feats, inp.leave_prefix_suffix);
    remove_tpa_prefixes(&mut title.text, inp.leave_prefix_suffix);
    title
}

/// What the flags 0 put around the decoded main title: the MAG prefix, `x_SetPrefix`'s prefix
/// and `x_SetSuffix`'s suffix.
struct Affixes {
    mag: &'static [u8],
    prefix: &'static [u8],
    suffix: Vec<u8>,
}

impl Affixes {
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4066-4093
    /// The affixes of the main title `main_title` (pre-decoded: `x_SetPrefix` and `x_SetSuffix`
    /// inspect `m_MainTitle`) made as `facts` says.
    fn of(
        inp: &DeflineInput<'_>,
        feats: Option<&dyn DeflineFeatures>,
        main_title: &[u8],
        facts: TitleFacts,
    ) -> Self {
        let prefix = set_prefix(inp, main_title, facts.multispecies);
        // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:2886-2911,3029-3039
        let walked = if inp.is_delta
            && (inp.unordered
                || matches!(inp.mi_tech, mol_info::TECH_HTGS_1 | mol_info::TECH_HTGS_2))
        {
            feats.and_then(|feats| feats.suffix_map_walk())
        } else {
            None
        };
        let gaps = walked.unwrap_or(inp.delta_gap_count);
        let suffix = set_suffix(
            inp,
            main_title,
            facts.organelle,
            facts.append_complete,
            gaps,
        );
        let mag: &[u8] = if !inp.metagenome_source.is_empty() {
            if prefix.is_empty() {
                b"MAG: "
            } else {
                b"MAG "
            }
        } else {
            b""
        };
        Affixes {
            mag,
            prefix,
            suffix,
        }
    }

    /// Whether none is put around the title.
    fn is_empty(&self) -> bool {
        self.mag.is_empty() && self.prefix.is_empty() && self.suffix.is_empty()
    }

    /// The title `decoded` with the affixes around it (not copied where there are none).
    fn around<'t>(&self, decoded: Cow<'t, [u8]>) -> Cow<'t, [u8]> {
        if self.is_empty() {
            return decoded;
        }
        let mut out = Vec::with_capacity(
            self.mag.len() + self.prefix.len() + decoded.len() + self.suffix.len(),
        );
        out.extend_from_slice(self.mag);
        out.extend_from_slice(self.prefix);
        out.extend_from_slice(&decoded);
        out.extend_from_slice(&self.suffix);
        Cow::Owned(out)
    }
}

/// `GenerateDefline` from its main title `main_title` (made as `facts` says) on:
/// `NStr::HtmlDecode`, the affixes of the flags 0 (none with `fLeavePrefixSuffix`,
/// `leave_prefix_suffix`), `x_CleanAndCompress` and the capital.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4066-4107
fn finish_defline(
    inp: &DeflineInput<'_>,
    feats: Option<&dyn DeflineFeatures>,
    main_title: &[u8],
    facts: TitleFacts,
    leave_prefix_suffix: bool,
) -> Result<Defline, UnknownEncoding> {
    let (mut decoded, _) = html_decode(main_title)?;
    trim_end_of(&mut decoded, b",;~ ");

    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4066-4093
    // `x_SetPrefix` and `x_SetSuffix` inspect pre-decoded `m_MainTitle`, while `decoded` is used
    // only to assemble `penult`. Avoid cloning `decoded` when no prefix/suffix/MAG applies.
    let penult = if !leave_prefix_suffix {
        Affixes::of(inp, feats, main_title, facts).around(decoded)
    } else {
        decoded
    };

    let (mut text, reads_past_end) = clean_and_compress(&penult, inp.is_aa);

    if !inp.is_pdb && !inp.is_patent && !inp.is_aa && !inp.is_seg && facts.capitalize {
        if let Some(first) = text.first_mut() {
            if first.is_ascii_lowercase() {
                first.make_ascii_uppercase();
            }
        }
    }

    Ok(Defline {
        text,
        reads_past_end,
    })
}

/// Single-owner `CDeflineGenerator::GenerateDefline` implementation used by every caller
/// (FASTA/DB search reports, `blastdbcmd`, and `makeblastdb -input_type asn1_txt|asn1_bin`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4107
pub(crate) fn generate_defline_core(
    inp: &DeflineInput<'_>,
    feats: Option<&dyn DeflineFeatures>,
) -> Result<Defline, UnknownEncoding> {
    let title = build_main_title_before_decoding(inp, feats);
    finish_defline(
        inp,
        feats,
        &title.text,
        title.facts,
        inp.leave_prefix_suffix,
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4107
/// `generate_defline_core` of `inp` without features with the flags 0 (`BioseqTitles`'
/// heading) and `fLeavePrefixSuffix` (its description; `inp.leave_prefix_suffix` is not read),
/// in one pass: the flag changes only a protein's title suffix (`MainTitle::protein_suffix`),
/// the TPA prefixes (`remove_tpa_prefixes`) and the affixes around the decoded title
/// (`Affixes`), so a heading that none of them changes is the description.
pub(crate) fn generate_defline_titles(inp: &DeflineInput<'_>) -> BioseqTitles {
    let title = build_main_title_before_prefixes(inp, None, true);
    let mut described = Cow::Borrowed(&*title.text);
    remove_tpa_prefixes(&mut described, true);
    let description = finish_defline(inp, None, &described, title.facts, true);
    let heading = if title.protein_suffix {
        let own = build_main_title_before_prefixes(inp, None, false);
        let mut headed = Cow::Borrowed(&*own.text);
        remove_tpa_prefixes(&mut headed, false);
        finish_defline(inp, None, &headed, own.facts, false)
    } else {
        let mut headed = Cow::Borrowed(&*title.text);
        remove_tpa_prefixes(&mut headed, false);
        if headed == described && Affixes::of(inp, None, &headed, title.facts).is_empty() {
            return BioseqTitles::one(&description);
        }
        finish_defline(inp, None, &headed, title.facts, false)
    };
    BioseqTitles::new(heading, description)
}

/// `GenerateDefline` of a Bioseq with the title `title` and the facts `ids` (`BioseqFacts`).
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:3928-4107
pub fn generate_bioseq_defline(
    title: &[u8],
    protein: bool,
    leave_prefix_suffix: bool,
    ids: &BioseqFacts,
) -> Result<Defline, UnknownEncoding> {
    let inp = ids.to_defline_input(title, protein, leave_prefix_suffix);
    generate_defline_core(&inp, None)
}

/// Whether `generate_bioseq_defline` makes the title of `title` and `ids` from the source of
/// the Bioseq.
pub fn bioseq_title_from_source(title: &[u8], ids: impl FnOnce() -> BioseqFacts) -> bool {
    let main_title = match title.iter().rposition(|byte| !b".,;~ ".contains(byte)) {
        Some(pos) => &title[..=pos],
        None => title,
    };
    if !main_title.is_empty() {
        return false;
    }
    let facts = ids();
    let inp = facts.to_defline_input(b"", false, false);
    if inp.is_pdb {
        set_title_from_pdb(&inp).is_empty()
    } else if inp.is_patent {
        set_title_from_patent(&inp).is_empty()
    } else {
        true
    }
}

/// The subject ID of the tabular formats for a subject with local ID `local_id` and title `title`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:787-789
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:482-496,522-532
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:218-242
#[inline]
pub fn tabular_subject_id(
    local_id: &[u8],
    title: &[u8],
    protein: bool,
) -> Result<Vec<u8>, UnknownEncoding> {
    listed_subject_id(replaced_local_text(local_id, title, false), || {
        generate_defline(title, protein, false).map(|defline| first_word(&defline.text).to_vec())
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-505
/// The text of the local id that `s_ReplaceLocalId` makes of a local id of the text `local_id`
/// of a Bioseq titled `title`: the title's first word, the local id's own text where the word is
/// empty or `keep` (the flag `parse_local`) is set.
pub fn replaced_local_text<'a>(local_id: &'a [u8], title: &'a [u8], keep: bool) -> &'a [u8] {
    let word = first_word(title);
    if keep || word.is_empty() {
        local_id
    } else {
        word
    }
}

/// The subject ID of the tabular formats of a subject whose local ID `s_ReplaceLocalId` made
/// `replaced` (`tabular_subject_id`; blast_formatter's `-parse_deflines` keeps the local ID's
/// text): `GetSeqIdList`'s first word of the title that `GenerateDefline` makes of the subject
/// Bioseq (`generated`: that word, `first_word` of the title of the flags 0) where `replaced`
/// names a local `Subject_` ID, else `replaced`.
#[inline]
pub fn listed_subject_id(
    replaced: &[u8],
    generated: impl FnOnce() -> Result<Vec<u8>, UnknownEncoding>,
) -> Result<Vec<u8>, UnknownEncoding> {
    if replaced.starts_with(b"Subject_") || contains_bytes(replaced, b"lcl|Subject_") {
        let token = generated()?;
        if !token.is_empty() {
            return Ok(token);
        }
    }
    Ok(replaced.to_vec())
}

/// The words of LOSAT's refusal of a title of punctuation that NCBI's `x_CleanAndCompress`
/// reads past the end of, naming the step rather than NCBI's C++ function
/// (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES` exception 12).
macro_rules! punctuation_title {
    () => {
        $crate::report::defline::punctuation_title!("NCBI BLAST+ 2.17.0 crashes")
    };
    ($outcome:literal) => {
        concat!(
            "of punctuation that NCBI BLAST+'s definition line generator reads past the end of (",
            $outcome,
            ")"
        )
    };
}
pub(crate) use punctuation_title;

/// The subject ID of the tabular formats of a database sequence without parsed Seq-ids.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:218-242
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532
pub fn database_subject_id(
    title: &[u8],
    ids: &BioseqFacts,
    protein: bool,
) -> Result<SubjectWord, &'static str> {
    let Ok(defline) = generate_bioseq_defline(title, protein, false, ids) else {
        return Ok(SubjectWord::Unknown);
    };
    if defline.reads_past_end {
        return Err(punctuation_title!());
    }
    let token = first_word(&defline.text);
    Ok(if token.is_empty() {
        SubjectWord::General
    } else {
        SubjectWord::Word(token.to_vec())
    })
}

/// What `GetSeqIdList` puts in the place of a database sequence's general id.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SubjectWord {
    Word(Vec<u8>),
    General,
    Unknown,
}

/// The first word of `text` (`GetSeqIdList`'s token of a title).
pub(crate) fn first_word(text: &[u8]) -> &[u8] {
    let end = text
        .iter()
        .position(|&byte| byte == b' ')
        .unwrap_or(text.len());
    &text[..end]
}

/// Whether `adjust_protein_title_suffix` can change `title` with some source.
pub fn protein_title_suffix_adjustable(title: &[u8]) -> bool {
    title
        .iter()
        .rposition(|byte| !b".,;~ ".contains(byte))
        .is_some_and(|end| title[end] == b']')
}

/// Whether the first word of the generated protein title can depend on the Bioseq's source.
pub fn protein_title_word_needs_source(title: &[u8]) -> bool {
    const PLAIN: [bool; 256] = {
        let mut plain = [false; 256];
        let mut byte = b'!';
        while byte <= b'~' {
            plain[byte as usize] =
                !matches!(byte, b'&' | b',' | b';' | b'.' | b'(' | b')' | b':' | b'~');
            byte += 1;
        }
        plain
    };
    let Some(end) = title.iter().rposition(|byte| !b".,;~ ".contains(byte)) else {
        return false;
    };
    let main = &title[..=end];
    if main[end] != b']' {
        return false;
    }
    if main.ends_with(b" [ ]") {
        return true;
    }
    let Some(space) = main.iter().position(|&byte| !PLAIN[byte as usize]) else {
        return true;
    };
    let next = main[space + 1..].first().copied().unwrap_or(b' ');
    !(space > 0
        && main[space] == b' '
        && !main[..space].eq_ignore_ascii_case(b"MAG")
        && (PLAIN[next as usize] || next == b'['))
}

#[cfg(test)]
#[path = "defline_tests.rs"]
mod tests;
