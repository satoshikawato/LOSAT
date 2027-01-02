//! The reader of the Seq-id of NCBI's ASN.1 text (`CObjectIStreamAsn` of a `CSeq_id`), every
//! alternative, as `ber` is its BER reader: the rpsbproc archive reader reads its Seq-ids with it.
//! Each value is read below the frame `at` that holds it (`asn_text_reader::Frame`), and the
//! posts of its strings are given to `posts` as they are read (`Reader::string`).
//! (The PSSM reader, psiblast and tblastn `-in_pssm`, and makeblastdb's mask reader read them with
//! the table-driven reader, which builds the same model, `report::serial::asn_types::seq_id`.)

use crate::report::serial::asn_text_reader::{
    AsnSource, Frame, OtherPointer, PointerType, Reader, ReplacedSink, Result,
};
use crate::report::serial::asn_types::read::Built;
use crate::report::serial::asn_types::{
    self,
    table::{member, named},
};
use crate::seqid::model::{
    Date, DateStd, Dbtag, GiimportId, IdPat, ObjectId, ParsedSeqId, PatentNumber, PatentSeqId,
    PdbSeqId, TextseqId, SEQ_ID_ALTERNATIVES,
};

impl<S: AsnSource> Reader<S> {
    // NCBI reference (598d8ae6): c++/src/objects/general/general.asn:78-80
    pub(crate) fn object_id<K: ReplacedSink + ?Sized>(
        &mut self,
        at: &Frame<'_>,
        posts: &mut K,
        built: &mut Built,
    ) -> Result<ObjectId> {
        let variant = self.choice::<{ named::OBJECT_ID }>(at, &["id", "str"], built)?;
        Ok(if variant.index() == 0 {
            ObjectId::Id(self.int4()?)
        } else {
            ObjectId::Str(self.string(&variant, posts)?)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objects/general/general.asn:71-73
    pub(crate) fn dbtag<K: ReplacedSink + ?Sized>(
        &mut self,
        at: &Frame<'_>,
        posts: &mut K,
        built: &mut Built,
    ) -> Result<Dbtag> {
        let mut members = self.begin_members::<{ named::DBTAG }>(at, &["db", "tag"], built)?;
        let (mut db, mut tag) = (None, None);
        while let Some(index) = self.next_member(&mut members, built)? {
            match index {
                0 => db = Some(self.string(members.at(), posts)?),
                _ => tag = Some(self.object_id(members.at(), posts, built)?),
            }
        }
        match (db, tag) {
            (Some(db), Some(tag)) => Ok(Dbtag { db, tag }),
            _ => Err(self.error("a mandatory member is missing")),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/general/general.asn:54-65
    pub(crate) fn date<K: ReplacedSink + ?Sized>(
        &mut self,
        at: &Frame<'_>,
        posts: &mut K,
        built: &mut Built,
    ) -> Result<Date> {
        let variant = self.choice::<{ named::DATE }>(at, &["str", "std"], built)?;
        if variant.index() == 0 {
            return Ok(Date::Str(self.string(&variant, posts)?));
        }
        const NAMES: [&str; 7] = ["year", "month", "day", "season", "hour", "minute", "second"];
        let mut date = DateStd {
            year: 0,
            month: None,
            day: None,
            season: None,
            hour: None,
            minute: None,
            second: None,
        };
        let mut year = false;
        let mut members = self.begin_members::<{ named::DATE_STD }>(&variant, &NAMES, built)?;
        while let Some(index) = self.next_member(&mut members, built)? {
            match index {
                0 => {
                    date.year = self.int4()?;
                    year = true;
                }
                1 => date.month = Some(self.int4()?),
                2 => date.day = Some(self.int4()?),
                3 => date.season = Some(self.string(members.at(), posts)?),
                4 => date.hour = Some(self.int4()?),
                5 => date.minute = Some(self.int4()?),
                _ => date.second = Some(self.int4()?),
            }
        }
        if !year {
            return Err(self.error("member year missing"));
        }
        Ok(Date::Std(date))
    }

    // NCBI reference (598d8ae6): c++/src/serial/objistr.cpp:1133-1221
    /// `ReadPointer` of `PDB-seq-id.rel`, a `CRef<Date>` at the member `at`: false for `NULL`,
    /// true for a `Date` (as it is, or after `:Date`). `@n` is NCBI's error, here a format error,
    /// and so is `:name` of another type, noted in `other` for the typed reader, which reads it
    /// on as NCBI does (`OtherPointer`). The pointer notes the class `Date` first, which NCBI's
    /// reader asks for where the member is read (`Built::begin`).
    fn date_pointer(
        &mut self,
        at: &Frame<'_>,
        built: &mut Built,
        other: &mut Option<OtherPointer>,
    ) -> Result<bool> {
        built.begin::<{ named::DATE }>();
        match self.pointer_type()? {
            PointerType::Null => Ok(false),
            PointerType::This => Ok(true),
            PointerType::Object => Err(self.error("invalid object index")),
            PointerType::Other => {
                let Some(id) = self.type_id()? else {
                    return Err(self.error("class name expected"));
                };
                let name = self.bytes(id);
                if name == asn_types::type_info(named::DATE).name().as_bytes() {
                    return Ok(true);
                }
                *other = Some(OtherPointer {
                    name: name.to_vec(),
                    declared: named::DATE,
                    steps: at.steps(),
                });
                Err(self.error("a value of another type"))
            }
        }
    }

    /// A `Seq-id` of any variant. `:name` of another type than `Date` where `PDB-seq-id.rel`
    /// belongs is noted in `other` and ends the read with a format error: the caller reads on
    /// with the typed reader (`OtherPointer`).
    // NCBI reference (598d8ae6): c++/src/objects/seqloc/seqloc.asn:24-74
    // NCBI reference (598d8ae6): c++/src/objects/biblio/biblio.asn:119-124
    // `gi` is `TGi`, an `Int8` in NCBI's 64-bit build.
    pub(crate) fn seq_id<K: ReplacedSink + ?Sized>(
        &mut self,
        at: &Frame<'_>,
        posts: &mut K,
        built: &mut Built,
        other: &mut Option<OtherPointer>,
    ) -> Result<ParsedSeqId> {
        let at = &self.choice::<{ named::SEQ_ID }>(at, &SEQ_ID_ALTERNATIVES, built)?;
        let variant = at.index();
        Ok(match variant {
            0 => ParsedSeqId::Local(self.object_id(at, posts, built)?),
            1 => ParsedSeqId::Gibbsq(self.int4()?),
            2 => ParsedSeqId::Gibbmt(self.int4()?),
            3 => {
                let mut members = self.begin_members::<{ named::GIIMPORT_ID }>(
                    at,
                    &["id", "db", "release"],
                    built,
                )?;
                let mut giim = GiimportId {
                    id: 0,
                    db: None,
                    release: None,
                };
                let mut id = false;
                while let Some(index) = self.next_member(&mut members, built)? {
                    match index {
                        0 => {
                            giim.id = self.int4()?;
                            id = true;
                        }
                        1 => giim.db = Some(self.string(members.at(), posts)?),
                        _ => giim.release = Some(self.string(members.at(), posts)?),
                    }
                }
                if !id {
                    return Err(self.error("member id missing"));
                }
                ParsedSeqId::Giim(giim)
            }
            8 => {
                let mut members =
                    self.begin_members::<{ named::PATENT_SEQ_ID }>(at, &["seqid", "cit"], built)?;
                let (mut seqid, mut cit) = (None, None);
                while let Some(index) = self.next_member(&mut members, built)? {
                    if index == 0 {
                        seqid = Some(self.int4()?);
                        continue;
                    }
                    let mut members = self.begin_members::<{ named::ID_PAT }>(
                        members.at(),
                        &["country", "id", "doc-type"],
                        built,
                    )?;
                    let (mut country, mut number, mut doc_type) = (None, None, None);
                    while let Some(index) = self.next_member(&mut members, built)? {
                        match index {
                            0 => country = Some(self.string(members.at(), posts)?),
                            1 => {
                                let variant = self.choice::<{ member::id_pat::ID.ty }>(
                                    members.at(),
                                    &["number", "app-number"],
                                    built,
                                )?;
                                let app = variant.index() == 1;
                                let text = self.string(&variant, posts)?;
                                number = Some(if app {
                                    PatentNumber::AppNumber(text)
                                } else {
                                    PatentNumber::Number(text)
                                });
                            }
                            _ => doc_type = Some(self.string(members.at(), posts)?),
                        }
                    }
                    let (Some(country), Some(id)) = (country, number) else {
                        return Err(self.error("a mandatory member is missing"));
                    };
                    cit = Some(IdPat {
                        country,
                        id,
                        doc_type,
                    });
                }
                let (Some(seqid), Some(cit)) = (seqid, cit) else {
                    return Err(self.error("a mandatory member is missing"));
                };
                ParsedSeqId::Patent(PatentSeqId { seqid, cit })
            }
            10 => ParsedSeqId::General(self.dbtag(at, posts, built)?),
            11 => ParsedSeqId::Gi(self.int8()?),
            14 => {
                let mut members = self.begin_members::<{ named::PDB_SEQ_ID }>(
                    at,
                    &["mol", "chain", "rel", "chain-id"],
                    built,
                )?;
                let mut pdb = PdbSeqId {
                    mol: Vec::new(),
                    chain: None,
                    rel: None,
                    chain_id: None,
                };
                let mut mol = false;
                while let Some(index) = self.next_member(&mut members, built)? {
                    match index {
                        0 => {
                            pdb.mol = self.string(members.at(), posts)?;
                            mol = true;
                        }
                        1 => pdb.chain = Some(self.int4()?),
                        2 => {
                            if self.date_pointer(members.at(), built, other)? {
                                pdb.rel = Some(Box::new(self.date(members.at(), posts, built)?));
                            }
                        }
                        _ => pdb.chain_id = Some(self.string(members.at(), posts)?),
                    }
                }
                if !mol {
                    return Err(self.error("member mol missing"));
                }
                ParsedSeqId::Pdb(pdb)
            }
            _ => {
                let mut members = self.begin_members::<{ named::TEXTSEQ_ID }>(
                    at,
                    &["name", "accession", "release", "version"],
                    built,
                )?;
                let mut id = TextseqId::default();
                while let Some(index) = self.next_member(&mut members, built)? {
                    match index {
                        0 => id.name = Some(self.string(members.at(), posts)?),
                        1 => id.accession = Some(self.string(members.at(), posts)?),
                        2 => id.release = Some(self.string(members.at(), posts)?),
                        _ => id.version = Some(self.int4()?),
                    }
                }
                match variant {
                    4 => ParsedSeqId::Genbank(id),
                    5 => ParsedSeqId::Embl(id),
                    6 => ParsedSeqId::Pir(id),
                    7 => ParsedSeqId::Swissprot(id),
                    9 => ParsedSeqId::Other(id),
                    12 => ParsedSeqId::Ddbj(id),
                    13 => ParsedSeqId::Prf(id),
                    15 => ParsedSeqId::Tpg(id),
                    16 => ParsedSeqId::Tpe(id),
                    17 => ParsedSeqId::Tpd(id),
                    18 => ParsedSeqId::Gpipe(id),
                    _ => ParsedSeqId::NamedAnnotTrack(id),
                }
            }
        })
    }
}
