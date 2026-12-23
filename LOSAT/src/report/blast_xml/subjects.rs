//! How a program's final hit lists name and measure their subjects in the XML (`Hit_id`,
//! `Hit_def`, `Hit_accession`, `Hit_len`; DESIGN_OF4 2.3).

use std::sync::Arc;

use anyhow::{Context, Result};

use crate::blastinput::fasta_reader::FastaRecord;
use crate::core::subject_pos::SubjectPos;
use crate::report::db_subject::{HitDescription, ParsedSubject};

use super::names::{self, Refusal};
use super::records::HitTaxonomy;

/// The subjects of a search, indexed by the subject number of its HSPs.
#[derive(Clone, Copy)]
pub enum XmlSubjects<'a> {
    /// A `-subject` set: the records as searched (`records[s_idx]`), named `Subject_N` with
    /// their titles; `length(s_idx)` is the record's own length (the whole record under
    /// `-subject_loc`). `protein`: whether the records are proteins (the definition line of a
    /// protein record is made differently).
    Records {
        records: &'a [FastaRecord],
        length: &'a dyn Fn(usize) -> usize,
        protein: bool,
        /// The queries that NCBI's scopes find for the records, by the subject index as the
        /// ordinal (`XmlSubjects::found`, line RG-XT item X7-6; the default finds none).
        found: FoundHits<'a>,
    },
    /// A database: the sequences with hits by rank (`ordinals[rank]` the ordinal id, whose OID
    /// `oids` gives, the stored title `titles.get(rank)`, `length(rank)` the sequence length).
    Database {
        ordinals: &'a [u32],
        oids: crate::seqdb::OidMap<'a>,
        titles: XmlTitles<'a>,
        /// The Blast-def-line taxid of each sequence by rank, 0 for none; only XML2 shows
        /// it. Empty where the program has not read them (outfmt 5 alone): every taxid is
        /// then 0.
        taxids: &'a [i32],
        /// What the taxonomy database said about each sequence's taxid by rank
        /// (`HitTaxonomy`); empty where nothing was asked: every one is `Unnamed`.
        taxonomy: &'a [HitTaxonomy],
        length: &'a dyn Fn(usize) -> usize,
        /// The subjects with parsed Seq-ids by rank (empty without them), whose names come from
        /// their definition lines (`SubjectNames::of_parsed`).
        parsed: &'a [Option<Arc<ParsedSubject>>],
        /// What the taxonomy database said about the taxid of each definition line of a subject
        /// with parsed Seq-ids, by rank (empty where nothing was asked;
        /// `algorithm::common::database::read_reported_taxonomy`).
        parsed_taxonomy: &'a [Vec<HitTaxonomy>],
        /// What the reports do at the `Hit` of each sequence by rank (`db_subject::HitLoads`: one
        /// whose `Hit` throws, one that no report loads), for `hit_names`.
        loads: &'a crate::report::db_subject::HitLoads,
        /// The queries that NCBI's scopes find for the sequences (`XmlSubjects::found`).
        found: FoundHits<'a>,
    },
}

/// The query Bioseqs that the `Hit`s of a search show in the place of the subjects whose Seq-align
/// ids NCBI's scope finds as queries (line RG item X7-2c; `-subject` records, line RG-XT item
/// X7-6): by the call's query and the database sequence's ordinal id or the record's subject index
/// (`report::query_bioseq::FoundFrom`; the default finds none), proteins where `protein`. Their
/// `Hit_id`, `Hit_def`, `Hit_accession`, XML2's `HitDescr` and `Hit_len` are the query record's
/// ([`SubjectNames::of_bioseq_record`]).
#[derive(Clone, Copy, Debug, Default)]
pub struct FoundHits<'a> {
    pub query_bioseqs: crate::report::query_bioseq::FoundFrom<'a>,
    pub protein: bool,
}

/// The stored titles of a database's sequences by rank.
#[derive(Clone, Copy)]
pub enum XmlTitles<'a> {
    /// The records of the listed sequences (`records[rank].title`).
    Records(&'a [FastaRecord]),
    /// The titles alone (blastp's `LOSAT_X_BPLISTEDLEAN`: the sequences in no final hit list
    /// share one empty title).
    Shared(&'a [Arc<[u8]>]),
}

impl<'a> XmlTitles<'a> {
    fn get(self, rank: usize) -> Option<&'a [u8]> {
        match self {
            XmlTitles::Records(records) => records.get(rank).map(|record| &record.title[..]),
            XmlTitles::Shared(titles) => titles.get(rank).map(|title| &title[..]),
        }
    }

    fn len(self) -> usize {
        match self {
            XmlTitles::Records(records) => records.len(),
            XmlTitles::Shared(titles) => titles.len(),
        }
    }
}

/// The names of a `Hit`.
#[derive(Clone)]
pub struct SubjectNames {
    pub id: Vec<u8>,
    /// The title as generated (`-subject`) or stored (`-db`), not yet replaced by
    /// `No definition line` when empty (`names::NO_DEFINITION_LINE`).
    pub title: Vec<u8>,
    pub accession: Vec<u8>,
    /// The `-db` sequence's Blast-def-line taxid, 0 for none and for a `-subject` record.
    pub taxid: i32,
    /// What the taxonomy database said about `taxid` (XML2 and JSON only).
    pub taxonomy: HitTaxonomy,
    /// The XML2 and JSON `HitDescr` list of a subject with parsed Seq-ids, one per definition
    /// line (empty for the others, which have one made of `id`, `title` and `accession`).
    pub descriptions: Vec<HitDescription>,
    /// The taxids that the volume looks up when it fetches a subject with parsed Seq-ids
    /// (`ParsedSubject::volume_taxids`; empty for the others, whose one is `taxid`).
    pub volume_taxids: Vec<i32>,
    /// Outfmt 5's `catch` names the `Hit` (`of_unknown`): `GenerateDefline` threw for the
    /// `-subject` record, or the walk of a database sequence's definition lines threw at one
    /// without a Seq-id (`of_parsed`). Outfmt 5 writes `Hit_len` 0.
    pub defline_thrown: bool,
    /// NCBI's scope gets no Bioseq for the database sequence
    /// (`ParsedSubject::scope_finds_none`): the names are the `catch`'s (`of_unknown`), and so is
    /// each `Hsp` (`writer::write_caught_hsp`).
    pub unloaded: bool,
    /// What the making of the `Hit` meets in NCBI's `try` past these names: the throw of the
    /// lookup of its Seq-align id ([`SubjectNames::lookup_throws`]) or the reads of the run's rank
    /// ([`SubjectNames::hit_read`]).
    pub making: HitMaking,
    /// The length that the `Hit` of XML2 and JSON writes in place of the record's own
    /// (`XmlHit::of`): that of the sequence that the lookup of the Seq-align id gives, where its
    /// Bioseq's build throws (`of_thrown`, `ParsedSubject::given_length`); `None` for the others.
    pub given_length: Option<usize>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-407
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:359-371
/// What the making of a `Hit` meets in NCBI's `try` past its names (`SubjectNames::making`). The
/// `try` loads the subject by its Seq-align id (`GetBioseqHandle`) before it ranks any id, so a
/// lookup that throws there reads no rank: one value holds either, in the room of the exception
/// (a held `Hit`, `blast_formatter::structured::HeldHit`, keeps dev's size).
#[derive(Clone)]
pub enum HitMaking {
    /// Neither: the names are the `Hit`'s.
    Plain,
    /// The exception that NCBI's lookup of the database sequence's Seq-align id throws where its
    /// `Hit` loads it (`of_thrown`, `db_subject::HitLoad::Throws`): the writer of each document
    /// decides what the `Hit` is (`XmlHit::lookup_throws`).
    LookupThrows(crate::ncbi_exception::NcbiException),
    /// The reads of the run's rank that the documents' making of the `Hit` makes where it ranks a
    /// `gi` (blast_formatter's subjects with parsed Seq-ids), with the names of NCBI's `catch`
    /// that a failed read gives (`read_at_hit`, `xml2_read_at_hit`). Boxed: almost every `Hit`
    /// reads nothing.
    Reads(Box<HitRead>),
}

impl HitMaking {
    /// The reads `read` (`Reads`) where `reads` and a read of the run's rank can still fail
    /// (`seqid::rank::may_fail`), else `Plain`; `read`, with the `catch`'s names, is made only
    /// then. A read that cannot fail gives the names made already, so a run whose value is
    /// readable, or whose failed reads are past, keeps no `catch`'s names per subject (review 2
    /// S4); the failures left only fall, so names made while none is left never need them.
    fn reads_if(reads: bool, read: impl FnOnce() -> HitRead) -> Self {
        if reads && crate::seqid::rank::may_fail() {
            HitMaking::Reads(Box::new(read()))
        } else {
            HitMaking::Plain
        }
    }
}

/// The reads of the run's rank that the making of a `Hit` makes (`HitMaking::Reads`).
#[derive(Clone)]
pub struct HitRead {
    /// Outfmt 5's (`ParsedSubject::xml_hit`).
    pub outfmt5: crate::seqid::rank::PrintedRank,
    /// XML2's and JSON's: the definition line whose `HitDescr` first ranks a `gi` and the read
    /// there (`ParsedSubject::hit_descriptions`), where the walk of the lines reaches it.
    pub xml2: Option<(usize, crate::seqid::rank::PrintedRank)>,
    /// The names of outfmt 5's `catch` (`SubjectNames::of_unknown`), whose one `HitDescr` (the
    /// Seq-align id) is the one that the `catch` of XML2 and JSON adds.
    pub caught: SubjectNames,
}

impl SubjectNames {
    /// The names of a `-subject` record `id` with the FASTA title `title` (`Subject_N` and the
    /// generated definition line), or where `GenerateDefline` throws the catch's
    /// (`SubjectNames::of_unknown` of `lcl|Subject_N`). `protein`: the record is a protein.
    pub fn of_record(id: &[u8], title: &[u8], protein: bool) -> Result<Self, Refusal> {
        Self::of_generated(
            id,
            crate::report::defline::generate_defline(title, protein, false),
        )
    }

    /// `of_record` of a record `id` whose Bioseq's `GenerateDefline` (no flags) gave `defline`.
    fn of_generated(
        id: &[u8],
        defline: Result<crate::report::defline::Defline, crate::report::defline::UnknownEncoding>,
    ) -> Result<Self, Refusal> {
        let Some((xml_id, title)) = names::xml_subject_names_of(id, defline)? else {
            return Ok(Self::of_unknown(names::fasta_id(id, None)));
        };
        Ok(SubjectNames {
            id: xml_id,
            title,
            accession: id.to_vec(),
            taxid: 0,
            taxonomy: HitTaxonomy::Unnamed,
            descriptions: Vec::new(),
            volume_taxids: Vec::new(),
            defline_thrown: false,
            unloaded: false,
            making: HitMaking::Plain,
            given_length: None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:399-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417
    /// The names of a `-subject` record whose `GenerateDefline` threw (`NStr::HtmlDecode` cannot
    /// guess its title's encoding), as NCBI's catch writes them: outfmt 5's `Hit_id`
    /// `kSeqId.AsFastaString()` (`fasta_id`), `Hit_def` and `Hit_accession` `Unknown` and `Hit_len`
    /// 0 (`defline_thrown`); XML2's and JSON's one `HitDescr` of that id alone, with the record's
    /// length.
    fn of_unknown(fasta_id: Vec<u8>) -> Self {
        SubjectNames {
            descriptions: vec![HitDescription {
                id: fasta_id.clone(),
                accession: Vec::new(),
                title: None,
                taxid: 0,
                taxonomy: HitTaxonomy::Unnamed,
            }],
            id: fasta_id,
            title: b"Unknown".to_vec(),
            accession: b"Unknown".to_vec(),
            taxid: 0,
            taxonomy: HitTaxonomy::Unnamed,
            volume_taxids: Vec::new(),
            defline_thrown: true,
            unloaded: false,
            making: HitMaking::Plain,
            given_length: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    /// The names of a subject whose Bioseq NCBI's scope does not get (an empty Bioseq handle,
    /// whose first read throws), of the Seq-align id's FASTA form `fasta_id`: those of the
    /// `catch` of each document (`of_unknown`; outfmt 5's `Unknown` and `Hit_len` 0, XML2's and
    /// JSON's `HitDescr` of the id alone) and the `catch`'s HSPs (`unloaded`). A database
    /// sequence that the scope finds otherwise (`of_parsed`), one whose Bioseq's load throws
    /// (`of_thrown`), and a `-subject` archive's Seq-align id that no Bioseq of the request holds.
    pub fn of_unloaded(fasta_id: Vec<u8>) -> Self {
        SubjectNames {
            unloaded: true,
            ..Self::of_unknown(fasta_id)
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:376-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The names of a database sequence whose load by its Seq-align id throws where its `Hit`
    /// loads it (`exception`, `db_subject::HitLoad::Throws`): those of NCBI's `catch` of outfmt 5
    /// (`of_unknown`'s, of the Seq-align id's FASTA form, `ParsedSubject::alignment_fasta`). Where
    /// only `GetBioseqNoData` throws while `GetSequenceLength` succeeds
    /// (`ParsedSubject::bioseq_load_throws`, line DBID pfoff-9), XML2 and JSON catch the load
    /// throw, succeed in `sequence::GetLength`, and write the `HitDescr` of the id alone with the
    /// length that it reads (the record's own, or that of the sequence the lookup gives,
    /// `given_length`) and caught HSPs (`unloaded: true`, `HitMaking::Plain`), while outfmt 5
    /// writes `Unknown`, `Hit_len` 0 and caught HSPs; otherwise XML2 and JSON raise `exception`
    /// (`lookup_throws`).
    pub fn of_thrown(
        subject: &ParsedSubject,
        exception: crate::ncbi_exception::NcbiException,
    ) -> Self {
        if subject.bioseq_load_throws() {
            return SubjectNames {
                given_length: subject.given_length(),
                ..Self::of_unloaded(subject.alignment_fasta())
            };
        }
        Self::of_lookup_throw(subject.alignment_fasta(), exception)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:405-417
    // NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:360-370
    /// The names of a subject whose `Hit` throws `exception` where it reads the subject's length
    /// or loads it, of the Seq-align id's FASTA form `fasta_id`: outfmt 5's `catch` (`of_unknown`:
    /// `Unknown`, `Hit_len` 0, the caught HSPs), while XML2 and JSON raise `exception`
    /// (`HitMaking::LookupThrows`). A database sequence whose lookup throws (`of_thrown`), and a
    /// Bioseq of the request that declares 4294967295 letters whose sequence map NCBI's scope has
    /// made (`GetBioseqLength` is then the map's length, which throws at a segment of 4294967295
    /// letters).
    pub fn of_lookup_throw(
        fasta_id: Vec<u8>,
        exception: crate::ncbi_exception::NcbiException,
    ) -> Self {
        SubjectNames {
            defline_thrown: false,
            making: HitMaking::LookupThrows(exception),
            ..Self::of_unknown(fasta_id)
        }
    }

    /// The names of a `-subject` record whose ids `-parse_deflines` read (`ParsedSubject::of_record`):
    /// its id list with the title's first word for an `lcl|Subject_` id among them, its generated
    /// title and the accessions of `ParsedSubject::record_xml_ids`; those of `of_record` for a
    /// record shown as one without the option (`ParsedSubject::shown_as_record`). Like a record
    /// without the option it has one `HitDescr` of these (no definition lines).
    pub fn of_believed(
        ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
        title: &[u8],
        protein: bool,
    ) -> Result<Self, Refusal> {
        Self::of_bioseq(ids, title, None, protein)
    }

    /// `of_believed` of a Bioseq of a blast_formatter request with the ids `ids`, its title
    /// descriptor's text `title` and the titles that NCBI generates of the whole Bioseq (`titles`;
    /// `None` for a record, whose titles are its title's).
    pub fn of_bioseq(
        ids: &crate::blastinput::fasta_reader::believed::BelievedIds,
        title: &[u8],
        titles: Option<crate::report::defline::BioseqTitles>,
        protein: bool,
    ) -> Result<Self, Refusal> {
        if ids.subject_local() {
            let defline = match titles {
                Some(titles) => titles.into_title(false),
                None => crate::report::defline::generate_defline(title, protein, false),
            };
            return Self::of_generated(ids.bare_id().as_bytes(), defline);
        }
        let mut subject = ParsedSubject::of_record(ids, title);
        if let Some(titles) = titles {
            subject = subject.with_bioseq_titles(titles);
        }
        Self::of_bioseq_record(&subject, protein)
    }

    /// The names of a record that NCBI's scope holds as a Bioseq of its ids without a
    /// Blast-def-line (`ParsedSubject::of_record`): a `-subject` record read with
    /// `-parse_deflines` (`of_believed`), a Bioseq of a blast_formatter request (`of_bioseq`,
    /// titled as NCBI generates the whole Bioseq's), and a query that the scope finds for a
    /// database sequence (`report::shown_bioseq::FoundBioseq`, line RG item X7-2c; a generated id
    /// `lcl|Query_N` is a local id, written `Query_N`): its id list (with the title's first word
    /// for an `lcl|Subject_` id among them, `ParsedSubject::record_xml_ids`), its generated title
    /// and the accession of its best id, where `GenerateDefline` throws the `catch`'s
    /// (`of_unknown` of the Seq-align id).
    pub fn of_bioseq_record(subject: &ParsedSubject, protein: bool) -> Result<Self, Refusal> {
        let Ok(title) = subject.bioseq_title(protein, false) else {
            return Ok(Self::of_unknown(subject.alignment_fasta()));
        };
        if title.reads_past_end {
            return Err(Refusal::ReadsPastEnd);
        }
        let xml_ids = subject.record_xml_ids(&title.text);
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-407
        // The ids are ranked where each document writes the `Hit`, in the `try` whose `catch`
        // writes the Seq-align id (`HitRead`): outfmt 5's `Hit_id`, and XML2's and JSON's one
        // `HitDescr`, the first line of the walk.
        let printed = xml_ids.printed;
        let making = HitMaking::reads_if(printed.reads(), || HitRead {
            outfmt5: printed,
            xml2: Some((0, printed)),
            caught: Self::of_unknown(subject.alignment_fasta()),
        });
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:393-406
        // The one XML2 `HitDescr` of a Bioseq without a Blast-def-line has the accession of the
        // best of its listed ids where that is not local (a database search's `Hit` writes the
        // accession of its names where it has no `HitDescr`, `blast_xml2::writer`; a `-subject`
        // record's `HitDescr` without an accession is the one that the writer makes of its names).
        let descriptions = vec![HitDescription {
            id: xml_ids.id.clone(),
            accession: xml_ids.listed_accession.unwrap_or_default(),
            title: Some(title.text.clone()),
            taxid: 0,
            taxonomy: HitTaxonomy::Unnamed,
        }];
        Ok(SubjectNames {
            id: xml_ids.id,
            title: title.text,
            accession: xml_ids.accession,
            taxid: 0,
            taxonomy: HitTaxonomy::Unnamed,
            descriptions,
            volume_taxids: Vec::new(),
            defline_thrown: false,
            unloaded: false,
            making,
            given_length: None,
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:156-190,212-243
    /// The names that XML2 and JSON write for a `Hit` whose Seq-align id (of FASTA form
    /// `alignment_fasta`) NCBI's scope answers with the Bioseq of the query `query` (a protein
    /// where `protein`): a Bioseq without Blast-def-lines, so one `HitDescr` of its ids
    /// (`GetSeqIdList`, which takes the title's first word for an `lcl|Subject_` id alone, and
    /// `GetSeqIdListString`: a local best id's content, e.g. `Query_1` of a generated id), the
    /// accession of a best id that is not local, and its generated title (`GenerateDefline` of
    /// its whole Bioseq, a PSSM's query of `-in_pssm` included: the found query's maker of every
    /// report, `QueryRecordRef::bioseq_record` and `QueryRecordRef::generated_bioseq_title`;
    /// [`Refusal::BioseqTitles`] where LOSAT does not make it), without taxid. Where
    /// `GenerateDefline` throws, the `catch`'s `HitDescr` of the Seq-align id alone. The caller
    /// writes the query's length (`GetBioseqLength`, `sequence::GetLength` in the `catch`).
    pub fn of_found_query(
        query: crate::report::query_bioseq::QueryRecordRef<'_>,
        protein: bool,
        alignment_fasta: Vec<u8>,
    ) -> Result<Self, Refusal> {
        let names = match query.believed {
            // `of_believed`'s branch of a `-subject` local id, of the found query's title.
            Some(ids) if ids.subject_local() => Self::of_generated(
                ids.bare_id().as_bytes(),
                query
                    .generated_bioseq_title(protein, false)
                    .ok_or(Refusal::BioseqTitles)?,
            )?,
            Some(ids) => Self::of_bioseq_record(
                &query.bioseq_record(ids).ok_or(Refusal::BioseqTitles)?,
                protein,
            )?,
            None => match names::generated_of(
                query
                    .generated_bioseq_title(protein, false)
                    .ok_or(Refusal::BioseqTitles)?,
            )? {
                Some(title) => SubjectNames {
                    id: query.local_id.as_bytes().to_vec(),
                    title,
                    descriptions: Vec::new(),
                    defline_thrown: false,
                    ..Self::of_unknown(Vec::new())
                },
                None => return Ok(Self::of_unknown(alignment_fasta)),
            },
        };
        if names.defline_thrown {
            return Ok(Self::of_unknown(alignment_fasta));
        }
        if !names.descriptions.is_empty() {
            return Ok(names);
        }
        // A local best id: no accession (blastxml2_format.cpp:395-401).
        Ok(SubjectNames {
            descriptions: vec![HitDescription {
                id: names.id.clone(),
                accession: Vec::new(),
                title: Some(names.title.clone()),
                taxid: 0,
                taxonomy: HitTaxonomy::Unnamed,
            }],
            defline_thrown: false,
            accession: Vec::new(),
            ..names
        })
    }

    /// The names of the database sequence `oid` with the stored title `title`
    /// (`gnl|BL_ORD_ID|n`, the title as stored: showdefline.cpp:265-303 reads the Blast-def-line's
    /// title).
    pub fn of_database_sequence(
        oid: crate::seqdb::Oid,
        title: &[u8],
        taxid: i32,
        taxonomy: HitTaxonomy,
    ) -> Self {
        SubjectNames {
            id: oid.fasta_id().into_bytes(),
            title: title.to_vec(),
            accession: oid.get().to_string().into_bytes(),
            taxid,
            taxonomy,
            descriptions: Vec::new(),
            volume_taxids: Vec::new(),
            defline_thrown: false,
            unloaded: false,
            making: HitMaking::Plain,
            given_length: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:370-371
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:380-415,422-428
    /// The names of a database sequence with parsed Seq-ids (`ParsedSubject::xml_hit` and
    /// `hit_descriptions`): `Hit_id`, `Hit_def` and `Hit_accession` of outfmt 5, and the
    /// `HitDescr` of each definition line of XML2 and JSON with what the taxonomy database said
    /// about its taxid (`taxonomy[i]` for definition line `i`; empty where nothing was asked).
    /// The walk of the lines throws at a line without a Seq-id (the handle of its null best id,
    /// before its taxid is looked up) and where `GetTaxInfo` does not know a taxid: the
    /// descriptions before that definition line stay, and the Seq-align id alone follows them.
    /// Where outfmt 5's walk throws (`xml_hit` gives `None`), its `Hit` is the `catch`'s
    /// (`of_unknown`: `Hit_len` 0), with the same XML2 descriptions and the real length there.
    /// A `Hit` whose lookup throws has the names of `of_thrown` (`HitNames::of`).
    pub fn of_parsed(subject: &ParsedSubject, taxonomy: &[HitTaxonomy]) -> Self {
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:399-407
        // An empty Bioseq handle throws at the first read of the `Hit`: the `catch`'s names.
        if subject.scope_finds_none() {
            return Self::of_unloaded(subject.alignment_fasta());
        }
        let (mut descriptions, reads_at) = subject.hit_descriptions();
        let lineless = subject
            .deflines()
            .iter()
            .position(|defline| defline.ids.is_empty());
        let mut stop = lineless.map(|at| (at, HitTaxonomy::Unnamed));
        for at in 0..lineless.unwrap_or(descriptions.len()) {
            match taxonomy.get(at) {
                Some(answer @ HitTaxonomy::NotFound(_)) => {
                    stop = Some((at, answer.clone()));
                    break;
                }
                Some(answer) => descriptions[at].taxonomy = answer.clone(),
                None => {}
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:368-373
        // The walk ranks each line's ids before anything else of the line, so it reads the run's
        // rank at the stop's line too (before its null best id's handle or `GetTaxInfo` throw).
        let xml2 = reads_at.filter(|&(at, _)| stop.as_ref().is_none_or(|&(stop, _)| at <= stop));
        if let Some((at, answer)) = stop {
            descriptions.truncate(at);
            descriptions.push(HitDescription {
                id: subject.alignment_fasta(),
                accession: Vec::new(),
                title: None,
                taxid: 0,
                taxonomy: answer,
            });
        }
        let volume_taxids = subject.volume_taxids();
        let (hit, printed) = subject.xml_hit();
        // The `catch`'s names that a failed read of the run's rank gives (XML2's and JSON's are
        // made from `descriptions` at the read, `xml2_read_at_hit`).
        let making = HitMaking::reads_if(
            printed != crate::seqid::rank::PrintedRank::none() || xml2.is_some(),
            || HitRead {
                outfmt5: printed,
                xml2,
                caught: Self::of_unknown(subject.alignment_fasta()),
            },
        );
        let Some((id, title, accession)) = hit else {
            return SubjectNames {
                descriptions,
                volume_taxids,
                making,
                ..Self::of_unknown(subject.alignment_fasta())
            };
        };
        SubjectNames {
            id,
            title,
            accession,
            taxid: 0,
            taxonomy: HitTaxonomy::Unnamed,
            descriptions,
            volume_taxids,
            defline_thrown: false,
            unloaded: false,
            making,
            given_length: None,
        }
    }

    /// The exception that NCBI's lookup of the database sequence's Seq-align id throws where its
    /// `Hit` loads it (`HitMaking::LookupThrows`); `None` for the others.
    pub fn lookup_throws(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        match &self.making {
            HitMaking::LookupThrows(exception) => Some(exception),
            HitMaking::Plain | HitMaking::Reads(_) => None,
        }
    }

    /// The reads of the run's rank that the documents' making of the `Hit` makes
    /// (`HitMaking::Reads`); `None`: no making reads it.
    pub fn hit_read(&self) -> Option<&HitRead> {
        match &self.making {
            HitMaking::Reads(read) => Some(read),
            HitMaking::Plain | HitMaking::LookupThrows(_) => None,
        }
    }

    // NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-407
    /// The names that outfmt 5's `Hit` writes, after the read of the run's rank that its making
    /// makes (`hit_read`): these, or where the read fails (the run's first of an unreadable
    /// value) those of NCBI's `catch` (the Seq-align id, `Unknown`, `Unknown`, `Hit_len` 0) with
    /// the failure, whose post NCBI writes inside the read, before the `Hit`.
    pub fn read_at_hit(&self) -> (&SubjectNames, Option<crate::seqid::rank::RankError>) {
        match self.hit_read() {
            Some(read) => match read.outfmt5.read() {
                Ok(()) => (self, None),
                Err(error) => (&read.caught, Some(error)),
            },
            None => (self, None),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:363-389, 412-417
    /// The names that the `Hit` of XML2 and JSON writes, after the read of the run's rank that
    /// its making makes (`HitRead::xml2`): these, or where the read fails (the run's first of an
    /// unreadable value) these with the `HitDescr` of the lines before the line that read it and
    /// then the `catch`'s one (the Seq-align id alone: NCBI pushes each line's `HitDescr` as it
    /// makes it, and the `catch` adds its own), with the failure, whose post NCBI writes inside
    /// the read. The length stays the record's (the `catch`'s `GetLength` of the Seq-align id).
    pub fn xml2_read_at_hit(
        &self,
    ) -> (
        std::borrow::Cow<'_, SubjectNames>,
        Option<crate::seqid::rank::RankError>,
    ) {
        let Some((read, (at, printed))) = self
            .hit_read()
            .and_then(|read| read.xml2.map(|xml2| (read, xml2)))
        else {
            return (std::borrow::Cow::Borrowed(self), None);
        };
        match printed.read() {
            Ok(()) => (std::borrow::Cow::Borrowed(self), None),
            Err(error) => {
                let mut descriptions = self.descriptions[..at].to_vec();
                descriptions.extend(read.caught.descriptions.iter().cloned());
                let names = SubjectNames {
                    descriptions,
                    making: HitMaking::Plain,
                    ..self.clone()
                };
                (std::borrow::Cow::Owned(names), Some(error))
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:357-360, 412-417
// (cited at `report::db_subject::ParsedSubject::lookup_throws`: the `Hit` loads its subject by
// the Seq-align id, and a lookup that throws there throws again outside the hit's `catch`)
/// What a `Hit` shows of its subject, made before the report (`SubjectNameCache`, and TBLASTN's
/// and BLASTX's names of the subjects with hits), by what the reports do at it
/// (`db_subject::HitLoads`, the one answer): the subject's names, those of NCBI's `catch` with the
/// exception of the lookup of its Seq-align id where the `Hit` loads it (`SubjectNames::of_thrown`,
/// which each document's writer writes or raises, `XmlHit::lookup_throws`); or nothing for a
/// subject that no report loads (its names are not made, so that nothing NCBI never reads is
/// refused). The names are boxed: a `Hit` that no report loads holds nothing.
#[derive(Clone)]
pub enum HitNames {
    Names(Box<SubjectNames>),
    Unread,
}

impl HitNames {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
    /// The names that a held XML2 or JSON report keeps until NCBI makes it
    /// (`held_report::HeldSearchHit`): what its writer reads (`blast_xml2::writer`), which writes
    /// the `HitDescr` list of a subject with parsed Seq-ids (`SubjectNames::descriptions`) in
    /// place of outfmt 5's `id`, `title` (the joined title of every definition line) and
    /// `accession`: those are kept only for a subject without the list.
    pub fn xml2_kept(&self) -> Self {
        let HitNames::Names(names) = self else {
            return HitNames::Unread;
        };
        let outfmt5 = |field: &Vec<u8>| {
            if names.descriptions.is_empty() {
                field.clone()
            } else {
                Vec::new()
            }
        };
        HitNames::Names(Box::new(SubjectNames {
            id: outfmt5(&names.id),
            title: outfmt5(&names.title),
            accession: outfmt5(&names.accession),
            taxid: names.taxid,
            taxonomy: names.taxonomy.clone(),
            descriptions: names.descriptions.clone(),
            volume_taxids: names.volume_taxids.clone(),
            defline_thrown: names.defline_thrown,
            unloaded: names.unloaded,
            making: match &names.making {
                HitMaking::LookupThrows(exception) => HitMaking::LookupThrows(exception.clone()),
                HitMaking::Plain | HitMaking::Reads(_) => HitMaking::Plain,
            },
            given_length: names.given_length,
        }))
    }

    /// The names of the subject `key` of `loads` as its `Hit` shows them: those of NCBI's `catch`
    /// for a `Hit` that throws (`HitLoad::Throws`, `SubjectNames::of_thrown` of `parsed`, the
    /// subject with parsed Seq-ids, which every subject whose lookup throws is), nothing for a
    /// subject that no report loads (`HitLoad::Unread`), else the names `make` makes, whose error
    /// (LOSAT's refusal of a title) is returned.
    pub fn of(
        loads: &crate::report::db_subject::HitLoads,
        key: usize,
        parsed: Option<&ParsedSubject>,
        make: impl FnOnce() -> Result<SubjectNames>,
    ) -> Result<Self> {
        use crate::report::db_subject::HitLoad;
        Ok(match (loads.load(key), loads.thrown(key)) {
            (HitLoad::Throws, Some(exception)) => {
                let subject = parsed.context(
                    "LOSAT internal error: a Hit whose lookup throws has no parsed Seq-ids",
                )?;
                HitNames::Names(Box::new(SubjectNames::of_thrown(
                    subject,
                    exception.clone(),
                )))
            }
            (HitLoad::Unread, _) => HitNames::Unread,
            _ => HitNames::Names(Box::new(make()?)),
        })
    }

    /// The names that the `Hit` shows. The `Hit` of a subject that no report loads is LOSAT's
    /// internal error: the hit loop ends at the `Hit` that throws before it (outfmt 13 to 16,
    /// whose writers raise its exception), as `HitLoads` does, and a held report's `Hit` whose
    /// Seq-align id the scope where the report is made finds as a query writes that query's
    /// record without reading these (`held_report::MadeRecord`, also in a report that fails; the
    /// find of the scope of the call's query, `SubjectNameCache::held`).
    pub fn names(&self) -> Result<&SubjectNames> {
        match self {
            HitNames::Names(names) => Ok(names),
            HitNames::Unread => {
                anyhow::bail!("LOSAT: the Hit of a subject that the reports do not load")
            }
        }
    }
}

impl XmlSubjects<'_> {
    /// The names of subject `s_idx`; `program` (`BLASTP`) names the program in the refusal of
    /// a title that NCBI crashes on (`Refusal`).
    pub fn names(&self, s_idx: usize, program: &str) -> Result<SubjectNames> {
        match self {
            XmlSubjects::Records {
                records, protein, ..
            } => {
                let record = records.get(s_idx).context("HSP of an unknown subject")?;
                match record.believed() {
                    Some(ids) => SubjectNames::of_believed(ids, &record.title, *protein),
                    None => {
                        SubjectNames::of_record(record.local_id.as_bytes(), &record.title, *protein)
                    }
                }
                .map_err(|refusal| refusal.error(program, "a subject title"))
            }
            XmlSubjects::Database {
                ordinals,
                oids,
                titles,
                taxids,
                taxonomy,
                parsed,
                parsed_taxonomy,
                ..
            } => {
                if let Some(subject) = parsed.get(s_idx).and_then(Option::as_deref) {
                    let answers = parsed_taxonomy.get(s_idx).map_or(&[][..], Vec::as_slice);
                    return Ok(SubjectNames::of_parsed(subject, answers));
                }
                let ordinal = *ordinals
                    .get(s_idx)
                    .context("HSP of an unknown database sequence")?;
                let title = titles
                    .get(s_idx)
                    .context("HSP of an unknown database sequence")?;
                let taxid = taxids.get(s_idx).copied().unwrap_or(0);
                let taxonomy = taxonomy.get(s_idx).cloned().unwrap_or_default();
                Ok(SubjectNames::of_database_sequence(
                    oids.oid(ordinal),
                    title,
                    taxid,
                    taxonomy,
                ))
            }
        }
    }

    /// The number of subjects that `names` can be asked for.
    pub fn count(&self) -> usize {
        match self {
            XmlSubjects::Records { records, .. } => records.len(),
            XmlSubjects::Database {
                ordinals, titles, ..
            } => ordinals.len().min(titles.len()),
        }
    }

    /// `Hit_len` of subject `s_idx`.
    pub fn length(&self, s_idx: usize) -> SubjectPos {
        match self {
            XmlSubjects::Records { length, .. } | XmlSubjects::Database { length, .. } => {
                length(s_idx) as SubjectPos
            }
        }
    }

    /// The query Bioseq that the scope of the call's query `q_idx` finds for subject `s_idx`
    /// ([`FoundHits`]: by the database sequence's ordinal id, or by the `-subject` record's
    /// subject index, line RG-XT item X7-6). One test on a search where no scope finds one.
    pub fn found(
        &self,
        q_idx: usize,
        s_idx: usize,
    ) -> Option<&crate::report::shown_bioseq::FoundBioseq> {
        let found = self.found_hits();
        if !found.query_bioseqs.any() {
            return None;
        }
        let ordinal = match self {
            XmlSubjects::Records { .. } => u32::try_from(s_idx).ok()?,
            XmlSubjects::Database { ordinals, .. } => *ordinals.get(s_idx)?,
        };
        found.query_bioseqs.of(q_idx, ordinal)
    }

    /// The queries that NCBI's scopes find for the subjects ([`FoundHits`]).
    fn found_hits(&self) -> FoundHits<'_> {
        match self {
            XmlSubjects::Records { found, .. } | XmlSubjects::Database { found, .. } => *found,
        }
    }

    /// `names` of subject `s_idx` as its `Hit` shows them (`HitNames::of`, by the database's
    /// `loads`; the records of a subject set are always loaded).
    pub fn hit_names(&self, s_idx: usize, program: &str) -> Result<HitNames> {
        match self {
            XmlSubjects::Records { .. } => self
                .names(s_idx, program)
                .map(|names| HitNames::Names(Box::new(names))),
            XmlSubjects::Database { loads, parsed, .. } => HitNames::of(
                loads,
                s_idx,
                parsed.get(s_idx).and_then(Option::as_deref),
                || self.names(s_idx, program),
            ),
        }
    }

    /// Whether the HSPs of subject `s_idx`, which follows subject `previous` in a hit list, are
    /// shown in `previous`'s `Hit` (`db_subject::joins_in_hit`): `-subject` records whose
    /// Seq-align ids (`BelievedIds::best`, the `alignment_id` of `ParsedSubject::of_record`) match
    /// (`db_subject::joined_in_reports`), or copies of one record of a database. NCBI's scope holds
    /// each record, which the batch's prefetch reads by its own id, so its alignments show its own
    /// letters and the hit the names and length of the first record (probes of line DBID item S7,
    /// `blastdb-ids-20261021/R/ad63/s7wk/HANDOVER1.md`; where the reports read the records one by
    /// one, `db_subject::refuse_weak_records`).
    pub fn joins(&self, previous: usize, s_idx: usize) -> bool {
        match self {
            XmlSubjects::Records { records, .. } => {
                match (
                    records.get(previous).and_then(FastaRecord::believed),
                    records.get(s_idx).and_then(FastaRecord::believed),
                ) {
                    (Some(earlier), Some(later)) => {
                        crate::report::db_subject::joined_in_reports(&earlier.best, &later.best)
                    }
                    _ => false,
                }
            }
            XmlSubjects::Database { parsed, .. } => {
                crate::report::db_subject::rank_joins_in_hit(parsed, previous, s_idx)
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:465-487
// (XML2 and JSON: blastxml2_format.cpp:480-497, the same.)
/// The HSP lists of a query's hit list `lists` that the XML, XML2 and JSON reports show as one
/// `Hit` each, in order: ranges of the lists, each of a subject and the subjects that follow it
/// whose hits it shows (`joins`, `XmlSubjects::joins`; a list of the same subject as the one before goes on its
/// `Hit`, as an id matches itself). `subject_of` gives the subject of a list, `None` for a list
/// without HSPs, which shows nothing (it can lie inside a range).
pub fn hit_ranges<T>(
    lists: &[T],
    subject_of: impl Fn(&T) -> Option<usize>,
    joins: impl Fn(usize, usize) -> bool,
) -> Vec<std::ops::Range<usize>> {
    let mut ranges: Vec<std::ops::Range<usize>> = Vec::new();
    let mut previous: Option<usize> = None;
    for (index, list) in lists.iter().enumerate() {
        let Some(s_idx) = subject_of(list) else {
            continue;
        };
        match (ranges.last_mut(), previous) {
            (Some(range), Some(previous)) if previous == s_idx || joins(previous, s_idx) => {
                range.end = index + 1
            }
            _ => ranges.push(index..index + 1),
        }
        previous = Some(s_idx);
    }
    ranges
}

/// The names of the subjects of a report, made once per subject (the definition line of a
/// subject is generated when it first has a hit, not again for each hit or each query that hits
/// it).
pub struct SubjectNameCache<'s, 'a> {
    subjects: &'s XmlSubjects<'a>,
    names: Vec<Option<HitNames>>,
    /// The names of the found queries' `Hit`s by (call's query, subject), made at their first
    /// use (`hit`; before the first byte for a held report's `Hit`s, which `held` reads).
    found: std::collections::HashMap<(usize, usize), HitNames>,
    /// The catch's names of the subjects that a dropped query's held report ties to it, by
    /// subject, made before the first byte (`make_dropped`).
    caught: std::collections::HashMap<usize, HitNames>,
}

/// The names that a `SubjectNameCache` made (`SubjectNameCache::into_made`), for the cache of a
/// later report call of the run over the same subjects (`SubjectNameCache::resume`).
#[derive(Default)]
pub struct MadeNames(Vec<Option<HitNames>>);

impl<'s, 'a> SubjectNameCache<'s, 'a> {
    pub fn new(subjects: &'s XmlSubjects<'a>) -> Self {
        Self::resume(subjects, MadeNames::default())
    }

    // No NCBI counterpart: LOSAT makes each name once (NCBI makes a `Hit`'s names in each report).
    /// A cache over `subjects` that starts with the names `made` by the cache of the run's report
    /// call before (`into_made`), where several calls write a run's reports (BLASTN's report
    /// stream): the names of a subject set's records are made of the record alone, so the calls
    /// make each once, as the one call of a run does, and hold no more names than it. A database's
    /// are not taken: they follow what its batch's reports load (`HitNames::of`, `HitLoads`), and
    /// its subjects are numbered within the batch.
    pub fn resume(subjects: &'s XmlSubjects<'a>, made: MadeNames) -> Self {
        let mut names = match subjects {
            XmlSubjects::Records { .. } => made.0,
            XmlSubjects::Database { .. } => Vec::new(),
        };
        debug_assert!(names.is_empty() || names.len() == subjects.count());
        names.resize_with(subjects.count(), || None);
        Self {
            subjects,
            names,
            found: std::collections::HashMap::new(),
            caught: std::collections::HashMap::new(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-532
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// The names and `Hit_len` of subject `s_idx`'s `Hit` in the report of the call's query
    /// `q_idx` (`XmlHit::of`'s): the query record's and its length where NCBI's scope finds a
    /// query for it (`XmlSubjects::found`, line RG item X7-2c: NCBI loads nothing of the
    /// sequence), else `get`'s names and `XmlSubjects::length`. `q_idx` is `None` for a report
    /// that NCBI's formatter makes after it dropped the queries from its scope
    /// (`blast_xml2::Xml2Run::query_dropped`, `StructuredXml::drops_queries`): no query is found
    /// there, the `Hit` shows the database's sequence (probes `m.psiblast.weak_*.f13`-`f16` of
    /// line RG item X7-2c, NCBI BLAST+ 2.17.0).
    pub fn hit(
        &mut self,
        q_idx: Option<usize>,
        s_idx: usize,
        program: &str,
    ) -> Result<(&SubjectNames, SubjectPos)> {
        if let Some((q_idx, bioseq)) =
            q_idx.and_then(|q_idx| Some((q_idx, self.subjects.found(q_idx, s_idx)?)))
        {
            let protein = self.subjects.found_hits().protein;
            let names: &HitNames = match self.found.entry((q_idx, s_idx)) {
                std::collections::hash_map::Entry::Occupied(names) => names.into_mut(),
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(HitNames::Names(Box::new(
                        SubjectNames::of_bioseq_record(&bioseq.record, protein)
                            .map_err(|refusal| refusal.error(program, "a query title"))?,
                    )))
                }
            };
            return Ok((names.names()?, bioseq.length() as SubjectPos));
        }
        let length = self.subjects.length(s_idx);
        Ok((self.get(s_idx, program)?.names()?, length))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:411-416
    /// The subject `s_idx` where the held report of the dropped query `query` (its record,
    /// `DroppedQueries::of`) shows it by the catch's names (`DroppedReport::hit` of no domain
    /// database: `DroppedHit::Caught`, line RG item X7-2c; the call's prefetch refused the
    /// sequences that the report cannot show, `ListedTitles::refuse_dropped_hits`).
    fn caught(
        &self,
        query: Option<&crate::report::query_bioseq::DroppedQuery>,
        s_idx: usize,
    ) -> Option<&'a ParsedSubject> {
        let XmlSubjects::Database { parsed, .. } = self.subjects else {
            return None;
        };
        let parsed: &'a [Option<Arc<ParsedSubject>>] = parsed;
        let subject = parsed.get(s_idx).and_then(Option::as_deref)?;
        let report = crate::report::query_bioseq::DroppedReport {
            query: Some(query?),
            domain: None,
        };
        (report.hit(subject) == crate::report::query_bioseq::DroppedHit::Caught).then_some(subject)
    }

    /// Makes, before the first byte, the names of subject `s_idx`'s `Hit` in the held report of
    /// the dropped query `query` where it shows the catch's names (`caught`: its Seq-align id
    /// alone, `SubjectNames::of_unknown`), which `held` reads where the report is made.
    pub(crate) fn make_dropped(
        &mut self,
        query: Option<&crate::report::query_bioseq::DroppedQuery>,
        s_idx: usize,
    ) {
        if let Some(subject) = self.caught(query, s_idx) {
            self.caught.entry(s_idx).or_insert_with(|| {
                HitNames::Names(Box::new(SubjectNames::of_unknown(
                    subject.alignment_fasta(),
                )))
            });
        }
    }

    /// Makes, before the first byte, the names of subject `s_idx`'s `Hit` in the held report of
    /// the call's query `q_idx` where the scope of that query finds a query for it (`hit`'s, which
    /// `held` reads where the report is made); a query title NCBI crashes on is refused here.
    pub(crate) fn make_found(&mut self, q_idx: usize, s_idx: usize, program: &str) -> Result<()> {
        if self.subjects.found(q_idx, s_idx).is_some() {
            self.hit(Some(q_idx), s_idx, program)?;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    /// The names and `Hit_len` of subject `s_idx`'s `Hit` in a held report of the call's query
    /// `q_idx` (`None` where the document drops the queries, as `hit`'s) whose query's record is
    /// `query` (`None`: a query that the report does not drop), as `hit` gives them where the
    /// report is not held: the found query's record and length where the scope of the call's
    /// query finds one (`XmlSubjects::found`, the find that the `Hit`'s rows read; made before the
    /// first byte, `make_found`), the catch's names where the report ties the subject to the
    /// dropped query (`make_dropped`), else those that `get` made (`made`), with
    /// `XmlSubjects::length`.
    pub(crate) fn held(
        &self,
        q_idx: Option<usize>,
        query: Option<&crate::report::query_bioseq::DroppedQuery>,
        s_idx: usize,
    ) -> Result<(&HitNames, SubjectPos)> {
        if let Some((q_idx, bioseq)) =
            q_idx.and_then(|q_idx| Some((q_idx, self.subjects.found(q_idx, s_idx)?)))
        {
            let names = self.found.get(&(q_idx, s_idx)).context(
                "LOSAT internal error: the found query's names of a held report's subject were \
                 not made",
            )?;
            return Ok((names, bioseq.length() as SubjectPos));
        }
        let length = self.subjects.length(s_idx);
        if self.caught(query, s_idx).is_none() {
            return Ok((self.made(s_idx)?, length));
        }
        let names = self.caught.get(&s_idx).context(
            "LOSAT internal error: the catch's names of a held report's subject were not made",
        )?;
        Ok((names, length))
    }

    /// The names made so far, for the cache of the run's next report call (`resume`).
    pub fn into_made(self) -> MadeNames {
        match self.subjects {
            XmlSubjects::Records { .. } => MadeNames(self.names),
            XmlSubjects::Database { .. } => MadeNames::default(),
        }
    }

    /// `XmlSubjects::hit_names` of subject `s_idx`, made on first use (a refusal is the error;
    /// the exception of a lookup is kept for the `Hit`, `SubjectNames::lookup_throws`).
    pub fn get(&mut self, s_idx: usize, program: &str) -> Result<&HitNames> {
        if self.names.get(s_idx).is_none_or(Option::is_none) {
            let made = self.subjects.hit_names(s_idx, program)?;
            *self
                .names
                .get_mut(s_idx)
                .context("HSP of an unknown subject")? = Some(made);
        }
        Ok(self.names[s_idx].as_ref().expect("made above"))
    }

    /// The names of subject `s_idx` that `get` made (a report held until a later point reads the
    /// names that its call made before the first byte).
    pub fn made(&self, s_idx: usize) -> Result<&HitNames> {
        self.names
            .get(s_idx)
            .and_then(Option::as_ref)
            .context("LOSAT internal error: the names of a held report's subject were not made")
    }
}

#[cfg(test)]
#[path = "subjects_tests.rs"]
mod tests;
