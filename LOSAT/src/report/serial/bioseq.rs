//! The one writer of NCBI's `Bioseq` (NCBI-Sequence) for the Bioseqs that LOSAT makes: the FASTA
//! record of a BLAST archive (`report::archive::bioseq`, NCBI's `CFastaReader`) and a database
//! sequence (blastdbcmd `-outfmt %b`, NCBI's `CSeqDB::GetBioseq`; a query location's in
//! blast_formatter `-outfmt 11`, NCBI's database loader). Each caller gives the ids, the
//! descriptors and the instance its Bioseq holds; this module makes the object stream's calls
//! (`Encoder`) for them, members in module order and only those that are set.
//!
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:36-73
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:262-329
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:331-337
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:346-358
//! NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:22-44
//! NCBI reference (598d8ae6): c++/src/objects/seqalign/seqalign.asn:74-81
//! NCBI reference (598d8ae6): c++/src/objects/general/general.asn:71-80
//! NCBI reference (598d8ae6): c++/src/objects/general/general.asn:128-148
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:1060-1066
//! NCBI reference (598d8ae6): c++/src/objects/seqfeat/seqfeat.asn:1174-1214

use crate::report::seqid::SeqId;
use crate::report::serial::encoder::{write_octets, Encoder};

/// A `Seqdesc` of the Bioseq's `descr`.
#[derive(Clone, Copy, Debug)]
pub enum Seqdesc<'a> {
    /// `title`.
    Title(&'a [u8]),
    /// `user`: a `User-object` of one field.
    User(UserObject<'a>),
    /// `source`: a `BioSource` whose `org` is `OrgSource`.
    Source(OrgSource<'a>),
}

/// A `User-object` whose `type` is the string `type_str` and whose `data` is one `User-field`
/// labelled with the string `label`.
#[derive(Clone, Copy, Debug)]
pub struct UserObject<'a> {
    pub type_str: &'a [u8],
    pub label: &'a [u8],
    /// The field's `num`.
    pub num: Option<i32>,
    pub data: UserData<'a>,
}

/// The `data` of a `User-field`.
#[derive(Clone, Copy, Debug)]
pub enum UserData<'a> {
    /// `str`.
    Str(&'a [u8]),
    /// `oss` of one OCTET STRING.
    Oss(&'a [u8]),
}

/// The `Org-ref` of a `BioSource` that holds no more than a `taxon` tag and the names of the
/// taxonomy database (`CSeqDBVol::x_GetTaxonomy`).
#[derive(Clone, Copy, Debug)]
pub struct OrgSource<'a> {
    pub taxname: Option<&'a [u8]>,
    pub common: Option<&'a [u8]>,
    /// The `id` tag of the `Dbtag` `taxon`.
    pub taxid: i32,
}

impl<'a> OrgSource<'a> {
    /// The source of the taxid `taxid` with the names `names` of the taxonomy database (`None`
    /// where its lookup found none): `x_GetTaxonomy` sets both names of a lookup that finds them.
    pub fn of(taxid: i32, names: Option<&'a crate::seqdb::taxdb::TaxNames>) -> Self {
        OrgSource {
            taxname: names.map(|names| names.scientific_name.as_slice()),
            common: names.map(|names| names.common_name.as_slice()),
            taxid,
        }
    }
}

/// The `Seq-data` of a `Seq-inst`.
#[derive(Clone, Copy, Debug)]
pub enum SeqData<'a> {
    Ncbi2na(&'a [u8]),
    Ncbi4na(&'a [u8]),
    /// The letters (a StringStore).
    Ncbieaa(&'a [u8]),
    Ncbistdaa(&'a [u8]),
}

/// The `Seq-inst` of a Bioseq: its `repr` (with the data or the extension it holds); `mol` `aa`
/// or `na`; the `length`; the `hist` where one is given.
#[derive(Clone, Copy, Debug)]
pub struct SeqInst<'a> {
    pub protein: bool,
    pub length: u32,
    pub repr: SeqRepr<'a>,
    pub hist: Option<SeqHistAlignment<'a>>,
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:521-545
/// The `hist` that NCBI's FASTA reader gives the Bioseq of a record whose first word had a range
/// (`CFastaReader::xCreateAlignment`): an `assembly` of one Seq-align, `type partial`, `dim 2`, a
/// Dense-seg of one segment from the record's generated id `new_id` at 0 to the defline's id
/// `old_id` at `start`. On the plus strand (`start` not above `end`) its length is
/// `end + 1 - start` and it has no strands; on the minus strand `start + 1 - end`, with the strands
/// plus and minus. The starts are NCBI's `TSignedSeqPos` (a start of 2^31 or more is written
/// negative), the length its `TSeqPos`, both computed in 32 bits as NCBI's are.
#[derive(Clone, Copy, Debug)]
pub struct SeqHistAlignment<'a> {
    pub new_id: SeqId<'a>,
    pub old_id: SeqId<'a>,
    /// `ParseRange`'s 0-based start and end of the range.
    pub start: u32,
    pub end: u32,
}

/// The `repr` of a `Seq-inst` and what it holds.
#[derive(Clone, Copy, Debug)]
pub enum SeqRepr<'a> {
    /// `virtual`, without data.
    Virtual,
    /// `raw`, with its `seq-data` where one is given (the database loader's Bioseq of a sequence
    /// whose letters it splits off holds none).
    Raw(Option<SeqData<'a>>),
    /// `delta`: an `ext` `delta` of a `Seq-literal` without data for each of these lengths (the
    /// database loader's slices of a longer sequence).
    Delta(&'a [u32]),
}

/// `kAsnDeflineObjLabel`, the type and the field label of the user object that holds a database
/// sequence's definition lines.
pub const ASN_DEFLINE_LABEL: &[u8] = b"ASN1_BlastDefLine";

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1306-1473
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1269-1303
/// The descriptors of `CSeqDB::GetBioseq`'s Bioseq of a database sequence, the one owner of them
/// for each reader (blastdbcmd `-outfmt %b`, the database loader's Bioseq of a query location):
/// the `title`, the user object of the stored definition lines `header` (`x_GetAsnDefline`, an
/// OCTET STRING; a Bioseq is made of a stored header with bytes, so it is always written), then a
/// `source` for each of `sources` (`x_GetTaxonomy`).
pub fn database_descr<'a>(
    title: &'a [u8],
    header: &'a [u8],
    sources: impl IntoIterator<Item = OrgSource<'a>>,
) -> Vec<Seqdesc<'a>> {
    let mut descr = vec![
        Seqdesc::Title(title),
        Seqdesc::User(UserObject {
            type_str: ASN_DEFLINE_LABEL,
            label: ASN_DEFLINE_LABEL,
            num: Some(1),
            data: UserData::Oss(header),
        }),
    ];
    descr.extend(sources.into_iter().map(Seqdesc::Source));
    descr
}

/// Writes the Bioseq of the ids `ids`, the descriptors `descr` (in their order; no `descr` member
/// when there is none) and the instance `inst`: as the element it is in a `SEQUENCE OF` / `SET OF`
/// (the caller has called `element()`), the value of a member, or a document the caller began.
/// `hand_on` is called between the parts of a long OCTET STRING (`encoder::write_octets`: a
/// `Seq-data` but `ncbieaa`, whose letters are a string), where the encoder's final bytes may be
/// handed on.
pub fn write_bioseq<E: Encoder>(
    enc: &mut E,
    ids: &[SeqId<'_>],
    descr: &[Seqdesc<'_>],
    inst: &SeqInst<'_>,
    hand_on: &mut dyn FnMut(&mut E),
) {
    enc.begin_sequence("Bioseq");
    enc.member("id", 0);
    enc.begin_list(true);
    for id in ids {
        enc.element();
        id.write(enc);
    }
    enc.end_list();
    enc.end_member();

    if !descr.is_empty() {
        enc.member("descr", 1);
        enc.begin_named("Seq-descr");
        enc.begin_list(true);
        for desc in descr {
            enc.element();
            write_seqdesc(enc, desc, hand_on);
        }
        enc.end_list();
        enc.end_named();
        enc.end_member();
    }

    enc.member("inst", 2);
    write_seq_inst(enc, inst, hand_on);
    enc.end_member();
    enc.end_sequence();
}

fn write_seqdesc<E: Encoder>(enc: &mut E, desc: &Seqdesc<'_>, hand_on: &mut dyn FnMut(&mut E)) {
    match desc {
        Seqdesc::Title(title) => {
            enc.variant("Seqdesc", "title", 4);
            enc.visible_str(title);
            enc.end_variant();
        }
        Seqdesc::User(user) => {
            enc.variant("Seqdesc", "user", 13);
            write_user_object(enc, user, hand_on);
            enc.end_variant();
        }
        Seqdesc::Source(source) => {
            enc.variant("Seqdesc", "source", 22);
            enc.begin_sequence("BioSource");
            enc.member("org", 2);
            write_org_ref(enc, source);
            enc.end_member();
            enc.end_sequence();
            enc.end_variant();
        }
    }
}

fn write_user_object<E: Encoder>(
    enc: &mut E,
    user: &UserObject<'_>,
    hand_on: &mut dyn FnMut(&mut E),
) {
    enc.begin_sequence("User-object");
    enc.member("type", 1);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(user.type_str);
    enc.end_variant();
    enc.end_member();
    enc.member("data", 2);
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("User-field");
    enc.member("label", 0);
    enc.variant("Object-id", "str", 1);
    enc.visible_str(user.label);
    enc.end_variant();
    enc.end_member();
    if let Some(num) = user.num {
        enc.member("num", 1);
        enc.int(num);
        enc.end_member();
    }
    enc.member("data", 2);
    match user.data {
        UserData::Str(text) => {
            enc.variant("User-field_data", "str", 0);
            enc.visible_str(text);
        }
        UserData::Oss(bytes) => {
            enc.variant("User-field_data", "oss", 9);
            enc.begin_list(false);
            enc.element();
            write_octets(enc, bytes, hand_on);
            enc.end_list();
        }
    }
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
}

fn write_org_ref<E: Encoder>(enc: &mut E, source: &OrgSource<'_>) {
    enc.begin_sequence("Org-ref");
    if let Some(taxname) = source.taxname {
        enc.member("taxname", 0);
        enc.visible_str(taxname);
        enc.end_member();
    }
    if let Some(common) = source.common {
        enc.member("common", 1);
        enc.visible_str(common);
        enc.end_member();
    }
    enc.member("db", 3);
    enc.begin_list(true);
    enc.element();
    enc.begin_sequence("Dbtag");
    enc.member("db", 0);
    enc.visible_str(b"taxon");
    enc.end_member();
    enc.member("tag", 1);
    enc.variant("Object-id", "id", 0);
    enc.int(source.taxid);
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
}

fn write_seq_inst<E: Encoder>(enc: &mut E, inst: &SeqInst<'_>, hand_on: &mut dyn FnMut(&mut E)) {
    enc.begin_sequence("Seq-inst");
    enc.member("repr", 0);
    match inst.repr {
        SeqRepr::Virtual => enc.enumerated("virtual", 1),
        SeqRepr::Raw(_) => enc.enumerated("raw", 2),
        SeqRepr::Delta(_) => enc.enumerated("delta", 8),
    }
    enc.end_member();
    enc.member("mol", 1);
    if inst.protein {
        enc.enumerated("aa", 3);
    } else {
        enc.enumerated("na", 4);
    }
    enc.end_member();
    enc.member("length", 2);
    // `TSeqPos`, an unsigned 32-bit length.
    write_seq_pos(enc, inst.length);
    enc.end_member();
    if let SeqRepr::Raw(Some(data)) = inst.repr {
        enc.member("seq-data", 6);
        match data {
            SeqData::Ncbi2na(bytes) => {
                enc.variant("Seq-data", "ncbi2na", 2);
                enc.begin_named("NCBI2na");
                write_octets(enc, bytes, hand_on);
            }
            SeqData::Ncbi4na(bytes) => {
                enc.variant("Seq-data", "ncbi4na", 3);
                enc.begin_named("NCBI4na");
                write_octets(enc, bytes, hand_on);
            }
            SeqData::Ncbieaa(letters) => {
                enc.variant("Seq-data", "ncbieaa", 7);
                enc.begin_named("NCBIeaa");
                enc.string_store(letters);
            }
            SeqData::Ncbistdaa(bytes) => {
                enc.variant("Seq-data", "ncbistdaa", 9);
                enc.begin_named("NCBIstdaa");
                write_octets(enc, bytes, hand_on);
            }
        }
        enc.end_named();
        enc.end_variant();
        enc.end_member();
    }
    if let SeqRepr::Delta(literals) = inst.repr {
        enc.member("ext", 7);
        enc.variant("Seq-ext", "delta", 3);
        enc.begin_named("Delta-ext");
        enc.begin_list(false);
        for &length in literals {
            enc.element();
            enc.variant("Delta-seq", "literal", 1);
            enc.begin_sequence("Seq-literal");
            enc.member("length", 0);
            // `TSeqPos`, as the instance's length.
            write_seq_pos(enc, length);
            enc.end_member();
            enc.end_sequence();
            enc.end_variant();
        }
        enc.end_list();
        enc.end_named();
        enc.end_variant();
        enc.end_member();
    }
    if let Some(hist) = &inst.hist {
        enc.member("hist", 8);
        write_seq_hist(enc, hist);
        enc.end_member();
    }
    enc.end_sequence();
}

/// A `TSeqPos` (an unsigned 32-bit position or length) as NCBI's stream writes it.
fn write_seq_pos<E: Encoder>(enc: &mut E, value: u32) {
    match i32::try_from(value) {
        Ok(value) => enc.int(value),
        Err(_) => enc.big_int(i64::from(value)),
    }
}

/// The `Seq-hist` of `hist` (`SeqHistAlignment`): its `assembly` of one Seq-align.
fn write_seq_hist<E: Encoder>(enc: &mut E, hist: &SeqHistAlignment<'_>) {
    // `xCreateAlignment`: `range_start > range_end` is a range of the minus strand.
    let minus = hist.start > hist.end;
    let len = if minus {
        hist.start.wrapping_add(1).wrapping_sub(hist.end)
    } else {
        hist.end.wrapping_add(1).wrapping_sub(hist.start)
    };
    enc.begin_sequence("Seq-hist");
    enc.member("assembly", 0);
    enc.begin_list(true);
    enc.element();
    enc.begin_sequence("Seq-align");
    enc.member("type", 0);
    enc.enumerated("partial", 3);
    enc.end_member();
    enc.member("dim", 1);
    enc.int(2);
    enc.end_member();
    enc.member("segs", 3);
    enc.variant("Seq-align_segs", "denseg", 1);
    enc.begin_sequence("Dense-seg");
    enc.member("dim", 0);
    enc.int(2);
    enc.end_member();
    enc.member("numseg", 1);
    enc.int(1);
    enc.end_member();
    enc.member("ids", 2);
    enc.begin_list(false);
    for id in [&hist.new_id, &hist.old_id] {
        enc.element();
        id.write(enc);
    }
    enc.end_list();
    enc.end_member();
    enc.member("starts", 3);
    enc.begin_list(false);
    enc.element();
    enc.int(0);
    enc.element();
    // `TSignedSeqPos` of the `TSeqPos` start.
    enc.int(hist.start as i32);
    enc.end_list();
    enc.end_member();
    enc.member("lens", 4);
    enc.begin_list(false);
    enc.element();
    write_seq_pos(enc, len);
    enc.end_list();
    enc.end_member();
    if minus {
        enc.member("strands", 5);
        enc.begin_list(false);
        for (name, value) in [("plus", 1), ("minus", 2)] {
            enc.element();
            enc.begin_named("Na-strand");
            enc.enumerated(name, value);
            enc.end_named();
        }
        enc.end_list();
        enc.end_member();
    }
    enc.end_sequence();
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
}
