//! When two Seq-ids are one `CSeq_id_Handle` in NCBI BLAST+ 2.17.0: the identity that
//! `makeblastdb`'s `CMaskedRangeSet` matches a mask's Seq-id and a database sequence's Seq-ids
//! by (`c++/src/app/blastdb/masked_range_set.hpp`, `.cpp`: a `map<CSeq_id_Handle, CConstRef<CSeq_loc>>`
//! per algorithm, filled with `CSeq_id_Handle::GetHandle` of the id and looked up the same way), and
//! that the object manager keys the ranges of a PSSM query's annotations by
//! (`objmgr::annot_index`, `CHandleRangeMap`; psiblast and tblastn `-in_pssm`
//! probes of line RG D3-1, `om/` cases `s_i*` and `s_o*`, agree with the rules below and with
//! [`mask_handle_order`]).
//!
//! `CSeq_id_Handle::GetHandle` is `CSeq_id_Mapper::GetHandle` = the `FindOrCreate` of the
//! alternative's tree (seq_id_handle.cpp:113-116, seq_id_mapper.cpp:121-125); two handles are
//! equal when `m_Packed` and `m_Info` are (seq_id_handle.hpp:193-200), so two Seq-ids are one
//! handle exactly when their tree gives them the same info and packed number. The rules of every
//! alternative, with the probes of NCBI 2.17.0 that settled them (98 cases, ASCII case only):
//!
//! - Case never matters in accessions, names, local string ids, `general` databases and string
//!   tags, patent country and number. It does in a Textseq-id's `release`, a PDB `chain-id`, and
//!   in PDB molecule names except their 2nd to 4th characters.
//! - What is present matters: a version, name or release set on one side only gives two handles.
//! - GenBank, EMBL and DDBJ are one tree. A Textseq-id with an accession only (no name, no
//!   release) whose accession packs (`CSeq_id_Textseq_Info::ParseAcc`, seq_id_tree.cpp:824-880)
//!   is one handle across the three; any other Textseq-id needs the same alternative too.
//! - A string never equals an integer: `local str "5"` is not `local id 5`, `general` tag `str
//!   "123"` is not tag `id 123` (the matching of `FindMatch` is not used).
//! - `swissprot` compares its `release` exactly (`sp|` reads as `"reviewed"`, `tr|` as
//!   `"unreviewed"`), `patent` country, number kind, number and sequence number, `pdb` the ids
//!   after `CSeq_id_PDB_Info::Normalize`, `gi`, `gibbsq` and `gibbmt` their number.
//! - A Textseq-id with neither accession nor name gets a new handle on every call: it matches
//!   nothing, itself included.
//!
//! Two things a pure function cannot give: the handle of a `giim` id ([`TreeHandle`]: the Giim
//! tree's `x_FindInfo` takes the first stored handle of the number whose Giimport-id is *not*
//! `Equals`, seq_id_tree.cpp:2926-2941, so the handle depends on the ids looked up before; the
//! caller keeps that tree, `writedb::mask_data::range_set`), and the order of the ranges that come
//! from two different handles with the same packed number ([`mask_handle_packed`]: their order is
//! the info's address; the caller refuses it where the two orders write different ranges).
//!
//! NCBI's `OBJECTS_PACK_TEXTID` and `OBJECTS_PACK_GENERAL` parameters (environment, or
//! `[OBJECTS] PACK_TEXTID` in the registry; seq_id_tree.cpp:692-707) turn packing off, which would
//! change the identity of EMBL/DDBJ ids and the order of ranges; LOSAT refuses them
//! (`blastinput::ncbi_environment`), so packing is always on here.
//!
//! The probes are in `tests/seqdb/mask_ids/` (`README.md` says how they were made).

use std::collections::{BTreeMap, HashMap};
use std::ops::Bound;

use super::model::{
    Date, DateStd, GiimportId, ObjectId, ParsedSeqId, PatentNumber, PdbSeqId, TextseqId,
};

/// A Seq-id whose handle a pure function cannot know: it is found in a tree whose state the
/// caller keeps.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum TreeHandle {
    /// A `giim` id: `CSeq_id_Giim_Tree::x_FindInfo` returns the first stored handle of the same
    /// `id` whose Giimport-id is NOT `Equals` (seq_id_tree.cpp:2926-2941), so the handle depends
    /// on the giim ids of that number made before it and their order. Ids of other numbers never
    /// share its handle.
    Giim { id: i32 },
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:193-207
/// The key of the `CSeq_id_Handle` that `CSeq_id_Handle::GetHandle` of the id gives in NCBI 2.17.0
/// (`CSeq_id_Mapper::GetHandle` -> `FindOrCreate`): two Seq-ids are one handle exactly when
/// their keys are equal. `Ok(None)`: a Textseq-id with neither accession nor name, which gets a
/// new handle on every call (seq_id_tree.cpp:1187-1198) and so is one handle with no Seq-id,
/// itself included.
pub(crate) fn mask_handle_key(id: &ParsedSeqId) -> Result<Option<Vec<u8>>, TreeHandle> {
    let mut key = Vec::new();
    Ok(mask_handle_key_into(id, &mut key)?.then_some(key))
}

/// Key byte sink: writes into a stack buffer for typical Seq-ids (zero heap allocation) and spills
/// to a `Vec<u8>` only when a key exceeds the inline capacity.
enum StackKeyBuf {
    Stack { buf: [u8; 128], len: usize },
    Heap(Vec<u8>),
}

impl StackKeyBuf {
    fn new() -> Self {
        Self::Stack {
            buf: [0; 128],
            len: 0,
        }
    }

    fn as_slice(&self) -> &[u8] {
        match self {
            Self::Stack { buf, len } => &buf[..*len],
            Self::Heap(vec) => vec.as_slice(),
        }
    }
}

trait KeySink {
    fn push(&mut self, byte: u8);
    fn extend_from_slice(&mut self, bytes: &[u8]);
    /// `extend_from_slice` of the bytes in lower case (ASCII), written as one run: the same bytes
    /// as a `push` of each byte's `to_ascii_lowercase`, without a `push` per byte.
    fn extend_lower(&mut self, bytes: &[u8]);
    /// The length `len` of the bytes that follow: 4 bytes, little-endian (as a `u32`), in a key;
    /// LEB128 in the compact form ([`compact_handle_key_into`]).
    #[inline]
    fn length(&mut self, len: usize) {
        self.extend_from_slice(&(len as u32).to_le_bytes());
    }
    /// The number `value`: 4 bytes, little-endian, in a key; zigzag-coded LEB128 in the compact
    /// form.
    #[inline]
    fn int32(&mut self, value: i32) {
        self.extend_from_slice(&value.to_le_bytes());
    }
}

impl KeySink for Vec<u8> {
    #[inline]
    fn push(&mut self, byte: u8) {
        Vec::push(self, byte);
    }

    #[inline]
    fn extend_from_slice(&mut self, bytes: &[u8]) {
        Vec::extend_from_slice(self, bytes);
    }

    #[inline]
    fn extend_lower(&mut self, bytes: &[u8]) {
        let start = self.len();
        Vec::extend_from_slice(self, bytes);
        self[start..].make_ascii_lowercase();
    }
}

impl KeySink for StackKeyBuf {
    #[inline]
    fn push(&mut self, byte: u8) {
        match self {
            Self::Stack { buf, len } if *len < buf.len() => {
                buf[*len] = byte;
                *len += 1;
            }
            Self::Stack { buf, len } => {
                let mut vec = Vec::with_capacity(buf.len() * 2);
                vec.extend_from_slice(&buf[..*len]);
                vec.push(byte);
                *self = Self::Heap(vec);
            }
            Self::Heap(vec) => vec.push(byte),
        }
    }

    #[inline]
    fn extend_from_slice(&mut self, bytes: &[u8]) {
        match self {
            Self::Stack { buf, len } if bytes.len() <= buf.len() - *len => {
                buf[*len..*len + bytes.len()].copy_from_slice(bytes);
                *len += bytes.len();
            }
            Self::Stack { buf, len } => {
                let mut vec = Vec::with_capacity((*len + bytes.len()).max(buf.len() * 2));
                vec.extend_from_slice(&buf[..*len]);
                vec.extend_from_slice(bytes);
                *self = Self::Heap(vec);
            }
            Self::Heap(vec) => vec.extend_from_slice(bytes),
        }
    }

    #[inline]
    fn extend_lower(&mut self, bytes: &[u8]) {
        match self {
            Self::Stack { buf, len } if bytes.len() <= buf.len() - *len => {
                for (to, &byte) in buf[*len..*len + bytes.len()].iter_mut().zip(bytes) {
                    *to = byte.to_ascii_lowercase();
                }
                *len += bytes.len();
            }
            _ => {
                self.extend_from_slice(bytes);
                let Self::Heap(vec) = self else {
                    unreachable!("a key past the stack buffer spills to the heap")
                };
                let start = vec.len() - bytes.len();
                vec[start..].make_ascii_lowercase();
            }
        }
    }
}

/// The sink of the compact form of a handle key ([`compact_handle_key_into`]): the bytes of the
/// key but each length ([`KeySink::length`]) and number ([`KeySink::int32`]) in LEB128, a number
/// zigzag-coded first.
struct CompactKey<'k>(&'k mut Vec<u8>);

impl CompactKey<'_> {
    fn leb128(&mut self, mut value: u64) {
        while value >= 0x80 {
            self.0.push((value & 0x7f) as u8 | 0x80);
            value >>= 7;
        }
        self.0.push(value as u8);
    }
}

impl KeySink for CompactKey<'_> {
    #[inline]
    fn push(&mut self, byte: u8) {
        self.0.push(byte);
    }

    #[inline]
    fn extend_from_slice(&mut self, bytes: &[u8]) {
        self.0.extend_from_slice(bytes);
    }

    #[inline]
    fn extend_lower(&mut self, bytes: &[u8]) {
        KeySink::extend_lower(&mut *self.0, bytes);
    }

    #[inline]
    fn length(&mut self, len: usize) {
        // The key's `u32` of the length, so that the two forms read one length alike.
        self.leb128(u64::from(len as u32));
    }

    #[inline]
    fn int32(&mut self, value: i32) {
        self.leb128(u64::from(((value << 1) ^ (value >> 31)) as u32));
    }
}

/// Borrowed `Object-id` tag for encoding a `local` or `general` handle key without cloning.
#[derive(Clone, Copy)]
pub(crate) enum ObjectTagRef<'a> {
    Id(i32),
    Str(&'a [u8]),
}

impl<'a> From<&'a ObjectId> for ObjectTagRef<'a> {
    fn from(tag: &'a ObjectId) -> Self {
        match tag {
            ObjectId::Id(id) => Self::Id(*id),
            ObjectId::Str(text) => Self::Str(text),
        }
    }
}

/// `f` of the bytes of [`mask_handle_key`] in a stack buffer (spilling to heap only for keys over
/// 128 bytes), so that a key that is only read (hashed) costs no heap allocation; `None` where
/// `mask_handle_key` gives `Ok(None)` or an error.
pub(crate) fn with_handle_key<R>(id: &ParsedSeqId, f: impl FnOnce(&[u8]) -> R) -> Option<R> {
    let mut key = StackKeyBuf::new();
    mask_handle_key_into_sink(id, &mut key)
        .ok()?
        .then(|| f(key.as_slice()))
}

/// `f` of the bytes of [`mask_handle_key`] for a Textseq-id of `id`'s alternative with borrowed
/// fields, in a stack buffer without cloning `id` or its fields.
pub(crate) fn with_textseq_handle_key<R>(
    id: &ParsedSeqId,
    accession: Option<&[u8]>,
    version: Option<i32>,
    name: Option<&[u8]>,
    release: Option<&[u8]>,
    f: impl FnOnce(&[u8]) -> R,
) -> Option<R> {
    let mut key = StackKeyBuf::new();
    key.push(handle_tree(id));
    textseq_fields_key(
        id.alternative(),
        accession,
        version,
        name,
        release,
        &mut key,
    )
    .then(|| f(key.as_slice()))
}

/// `f` of the bytes of [`mask_handle_key`] for a `local` (`db = None`) or `general` (`db = Some`)
/// Seq-id whose tag is borrowed via [`ObjectTagRef`], without allocating a `ParsedSeqId`.
pub(crate) fn with_object_handle_key<R>(
    id: &ParsedSeqId,
    db: Option<&[u8]>,
    tag: ObjectTagRef<'_>,
    f: impl FnOnce(&[u8]) -> R,
) -> R {
    let mut key = StackKeyBuf::new();
    key.push(handle_tree(id));
    push_object_handle_body(&mut key, db, tag);
    f(key.as_slice())
}

/// [`mask_handle_key`] written to the end of `key` (a buffer that its caller keeps, so that a key
/// costs no allocation of its own): `Ok(false)` where `mask_handle_key` gives `Ok(None)`.
pub(crate) fn mask_handle_key_into(
    id: &ParsedSeqId,
    key: &mut Vec<u8>,
) -> Result<bool, TreeHandle> {
    mask_handle_key_into_sink(id, key)
}

/// [`mask_handle_key_into`] in a compact form: the same writer, each length and number of the key
/// in LEB128 (a number zigzag-coded first) instead of 4 bytes, so that `gb|AB123456.1|` takes 13
/// bytes instead of 19. The writer gives a Seq-id one sequence of bytes, lengths and numbers, of
/// which a key and a compact form are each a code that reads back alone (a length or number of a
/// key is 4 bytes, of a compact form a LEB128 run), so two Seq-ids' compact forms are equal
/// exactly where their keys are: one handle. For a store that keeps the handles it compares
/// (`seqid::relation::QueryHandles`). Where it gives `Ok(false)` it may have written a part.
pub(crate) fn compact_handle_key_into(
    id: &ParsedSeqId,
    key: &mut Vec<u8>,
) -> Result<bool, TreeHandle> {
    mask_handle_key_into_sink(id, &mut CompactKey(key))
}

fn mask_handle_key_into_sink(id: &ParsedSeqId, key: &mut impl KeySink) -> Result<bool, TreeHandle> {
    key.push(handle_tree(id));
    match id {
        // CSeq_id_Local_Tree: strings without case, integers exactly, a string never an integer
        // (seq_id_tree.cpp:1998-2011, seq_id_tree.hpp:767-768).
        ParsedSeqId::Local(tag) => push_object_handle_body(key, None, ObjectTagRef::from(tag)),
        // CSeq_id_int_Tree: the integer (seq_id_tree.cpp:412-424, 502-527).
        ParsedSeqId::Gibbsq(number) | ParsedSeqId::Gibbmt(number) => {
            key.extend_from_slice(&number.to_le_bytes());
        }
        // CSeq_id_Gi_Tree: the GI; GI 0 has an info of its own (seq_id_tree.cpp:609-627).
        ParsedSeqId::Gi(gi) => key.extend_from_slice(&gi.to_le_bytes()),
        ParsedSeqId::Giim(giim) => return Err(TreeHandle::Giim { id: giim.id }),
        // CSeq_id_Patent_Tree: country and number (or application number) without case, the
        // kind of number, the sequence number; doc-type is not indexed (seq_id_tree.cpp:3074-3146).
        ParsedSeqId::Patent(patent) => {
            push_lower(key, &patent.cit.country);
            let (kind, number) = match &patent.cit.id {
                PatentNumber::Number(number) => (b'n', number),
                PatentNumber::AppNumber(number) => (b'a', number),
            };
            key.push(kind);
            push_lower(key, number);
            key.extend_from_slice(&patent.seqid.to_le_bytes());
        }
        // CSeq_id_General_Tree: db without case; a string tag without case, an integer tag exactly,
        // a string never an integer. Packed or plain, the classes are the same
        // (seq_id_tree.cpp:2578-2655, seq_id_tree.hpp:813-818, 918-925).
        ParsedSeqId::General(dbtag) => {
            push_object_handle_body(key, Some(&dbtag.db), ObjectTagRef::from(&dbtag.tag));
        }
        // CSeq_id_PDB_Tree: `Equals` of the normalized ids (seq_id_tree.cpp:3408-3464, 3502-3523).
        ParsedSeqId::Pdb(pdb) => push_pdb_normalized(key, pdb),
        _ => {
            let Some(text) = id.textseq() else {
                unreachable!("the other alternatives are Textseq-ids")
            };
            return Ok(textseq_key(id, text, key));
        }
    }
    Ok(true)
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:359-388
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
/// The key of the info (`CSeq_id_Info`) of the handle that `CSeq_id_Handle::GetHandle` of the id gives:
/// two Seq-ids whose keys are equal share one info, and `GetSeqId()` of either handle is made from
/// the Seq-id that made it ([`handle_seq_id`]). It is [`mask_handle_key`] but for a Textseq-id that
/// packs: its info is shared by every accession with the same prefix (without case), number of
/// digits and version (the packed tree's `TKey`), whatever the number and, in the GenBank tree,
/// whatever the alternative (GenBank, EMBL or DDBJ).
pub(crate) fn mask_info_key(id: &ParsedSeqId) -> Result<Option<Vec<u8>>, TreeHandle> {
    if let Some(text) = id.textseq().filter(|text| textseq_packs(text)) {
        let accession = text
            .accession
            .as_deref()
            .expect("a packed Textseq-id has an accession");
        let (prefix_len, digits) =
            textseq_packed_split(accession).expect("a packed Textseq-id splits");
        let mut key = vec![handle_tree(id), b'I'];
        push_lower(&mut key, &accession[..prefix_len]);
        key.extend((digits as u32).to_le_bytes());
        push_opt_i32(&mut key, text.version);
        return Ok(Some(key));
    }
    mask_handle_key(id)
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:244-275
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
/// The shared info family of a packed GenBank, EMBL or DDBJ accession (`mask_info_key` for the
/// three alternatives that share one tree, `handle_tree`): lower-cased prefix (at most 7 bytes),
/// prefix length, packed digit count and optional version. Fixed-size so callers test whether a
/// run mixes these three alternatives without heap allocation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct PackedGenbankFamily {
    prefix: [u8; 7],
    prefix_len: u8,
    digits: u8,
    version: Option<i32>,
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:244-275
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
/// Returns the [`PackedGenbankFamily`] of `id` when `id` is a GenBank, EMBL or DDBJ id whose
/// accession packs (`textseq_packs`); `None` for every other Seq-id (no other Seq-id can share
/// a `mask_info_key` across two alternatives).
pub(crate) fn packed_genbank_family(id: &ParsedSeqId) -> Option<PackedGenbankFamily> {
    (id.textseq())
        .filter(|text| text.name.is_none() && text.release.is_none())
        .and_then(|_| nameless_genbank_family(id))
}

/// `packed_genbank_family` of `id` without its name and release.
fn nameless_genbank_family(id: &ParsedSeqId) -> Option<PackedGenbankFamily> {
    let text = match id {
        ParsedSeqId::Genbank(text) | ParsedSeqId::Embl(text) | ParsedSeqId::Ddbj(text) => text,
        _ => return None,
    };
    let acc = text.accession.as_deref()?;
    let (prefix_len, digits) = textseq_packed_split(acc)?;
    let mut prefix = [0u8; 7];
    for (dst, &src) in prefix.iter_mut().zip(&acc[..prefix_len]) {
        *dst = src.to_ascii_lowercase();
    }
    Some(PackedGenbankFamily {
        prefix,
        prefix_len: prefix_len as u8,
        digits: digits as u8,
        version: text.version,
    })
}

/// Which Seq-ids the output of a run writes with their type (`gb`, `emb`, `dbj`), so that the type
/// that their info has ([`InfoTypes`]) shows
/// (`report::query_bioseq::FoundWriters::types_written`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum TypesWritten {
    /// None: accessions alone.
    None,
    /// The id of a query's Seq-loc and of a subject's Seq-align (outfmt 8, 9 and 12).
    SeqAlignIds,
    /// Any id of a record.
    #[default]
    All,
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
/// The types (GenBank, EMBL, DDBJ) of Seq-ids by the info that their handles share
/// ([`PackedGenbankFamily`]): NCBI gives every handle of an info the type of the Seq-id that made
/// it (`GetPackedSeqId`), also a handle of another accession.
#[derive(Clone, Debug, Default)]
pub(crate) struct InfoTypes {
    infos: rustc_hash::FxHashMap<PackedGenbankFamily, InfoType>,
    mixed: Option<Box<ParsedSeqId>>,
}

/// What the Seq-ids noted of one info say of it ([`InfoTypes`]).
#[derive(Clone, Debug)]
struct InfoType {
    /// The type of the first Seq-id noted (`ParsedSeqId::alternative`).
    first: u8,
    /// Whether the output writes a type of the info.
    written: bool,
    /// The first Seq-id noted that a report may write and that has another type than `first`.
    other: Option<Box<ParsedSeqId>>,
}

impl InfoTypes {
    /// Notes the ids `ids` of a record, whose Seq-loc or Seq-align id is `seq_align_id`, in a run whose
    /// output writes the types `written`; `named`: also those with a name or release, by their ids
    /// without it; `shown`: whether a report may write them. The ids of a query that NCBI reads as an
    /// earlier one are written nowhere: they only make an info that no id before made.
    pub(crate) fn note(
        &mut self,
        (ids, seq_align_id): (&[ParsedSeqId], &ParsedSeqId),
        written: TypesWritten,
        (named, shown): (bool, bool),
    ) {
        if written == TypesWritten::None {
            return;
        }
        for id in ids {
            let family = match named {
                true => nameless_genbank_family(id),
                false => packed_genbank_family(id),
            };
            let Some(info) = family else {
                continue;
            };
            let info = self.infos.entry(info).or_insert(InfoType {
                first: id.alternative(),
                written: false,
                other: None,
            });
            info.written |= shown && (written == TypesWritten::All || id == seq_align_id);
            if shown && info.first != id.alternative() && info.other.is_none() {
                info.other = Some(Box::new(id.clone()));
            }
            if info.written && self.mixed.is_none() {
                self.mixed.clone_from(&info.other);
            }
        }
    }

    /// Whether NCBI gives the handle of `id` another type than its own, where one of the ids `before`
    /// has its info and was noted before it: that of the first Seq-id noted of the info.
    pub(crate) fn gives_other_type(&self, before: &[ParsedSeqId], id: &ParsedSeqId) -> bool {
        let Some(family) = packed_genbank_family(id) else {
            return false;
        };
        (before.iter()).any(|id| packed_genbank_family(id) == Some(family))
            && (self.infos.get(&family)).is_some_and(|info| info.first != id.alternative())
    }

    /// The Seq-id of another type than the one that made its info, of the first info with two types
    /// of which the output writes one.
    pub(crate) fn mixed(&self) -> Option<&ParsedSeqId> {
        self.mixed.as_deref()
    }
}

/// The key of a Textseq-id written to `key` (which holds its tree): `false` for one with neither
/// accession nor name.
fn textseq_key(id: &ParsedSeqId, text: &TextseqId, key: &mut impl KeySink) -> bool {
    textseq_fields_key(
        id.alternative(),
        text.accession.as_deref(),
        text.version,
        text.name.as_deref(),
        text.release.as_deref(),
        key,
    )
}

/// The key of a Textseq-id's borrowed fields written to `key` (which holds its tree).
fn textseq_fields_key(
    alternative: u8,
    accession: Option<&[u8]>,
    version: Option<i32>,
    name: Option<&[u8]>,
    release: Option<&[u8]>,
    key: &mut impl KeySink,
) -> bool {
    if accession.is_none() && name.is_none() {
        return false;
    }
    // Packed (seq_id_tree.cpp:1165-1185): accession only (name and release unset) and `ParseAcc`
    // gives a key: the accession without case and the version; the alternative is not part of the
    // key, so GenBank, EMBL and DDBJ share it (one tree, 253-257).
    if name.is_none() && release.is_none() {
        if let Some(accession) = accession {
            if textseq_packed_split(accession).is_some() {
                key.push(b'P');
                push_lower(key, accession);
                push_opt_i32(key, version);
                return true;
            }
        }
    }
    // Plain (`x_FindStrInfo` + `x_Equals`, seq_id_tree.cpp:1064-1131): the alternative, each
    // member's presence, accession and name without case, release and version exactly.
    key.push(b'L');
    key.push(alternative);
    push_opt_lower(key, accession);
    push_opt_lower(key, name);
    push_opt_bytes(key, release);
    push_opt_i32(key, version);
    true
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1581-1628
/// The compact form ([`compact_handle_key_into`]) of a Textseq-id with an accession, read back:
/// what `CSeq_id_Textseq_Tree::FindReverseMatch` compares of two handles.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AccessionForm<'f> {
    tree: u8,
    /// `None`: a packed handle, which keeps no alternative.
    alternative: Option<u8>,
    /// Without case.
    accession: &'f [u8],
    version: Option<i32>,
    /// Whether the id has a name or a release (never a packed handle's).
    named: bool,
}

impl<'f> AccessionForm<'f> {
    /// The form `form`; `None` for the handle of any other id.
    pub(crate) fn of(form: &'f [u8]) -> Option<Self> {
        let mut rest = form;
        let tree = take_byte(&mut rest)?;
        if !TEXT_TREES.contains(&tree) {
            return None;
        }
        // The order of `textseq_fields_key`.
        if take_byte(&mut rest)? == b'P' {
            return Some(Self {
                tree,
                alternative: None,
                accession: take_bytes(&mut rest)?,
                version: take_opt(&mut rest, take_i32)?,
                named: false,
            });
        }
        let alternative = Some(take_byte(&mut rest)?);
        let accession = take_opt(&mut rest, take_bytes)??;
        let name = take_opt(&mut rest, take_bytes)?;
        let release = take_opt(&mut rest, take_bytes)?;
        Some(Self {
            tree,
            alternative,
            accession,
            version: take_opt(&mut rest, take_i32)?,
            named: name.is_some() || release.is_some(),
        })
    }

    /// The accession, whatever its tree: a lookup finds an id of it in every tree
    /// (`GetMatchingHandles`), and ids that differ in it match nothing of each other but by a name.
    pub(crate) fn accession_key(&self) -> (u8, Vec<u8>) {
        let (kind, accession) = self.link();
        (kind, accession.to_vec())
    }

    /// The parts of [`Self::accession_key`].
    pub(crate) fn link(&self) -> (u8, &'f [u8]) {
        (0, self.accession)
    }

    /// The accession without case, and its version.
    pub(crate) fn accession_version(&self) -> (&'f [u8], Option<i32>) {
        (self.accession, self.version)
    }

    /// Whether the handle packs (`m_Packed`), so that its form keeps no alternative.
    pub(crate) fn packs(&self) -> bool {
        self.alternative.is_none()
    }

    /// Whether `FindReverseMatch` of this id gives the handle `held`: one of the same tree with
    /// the accession, whatever its name, release and alternative, and with the version or none.
    pub(crate) fn reverse_matches(&self, held: &AccessionForm<'_>) -> bool {
        self.tree == held.tree
            && self.accession == held.accession
            && (held.version.is_none() || held.version == self.version)
    }

    /// Whether the id has a name or a release.
    pub(crate) fn is_named(&self) -> bool {
        self.named
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3160-3205
    /// The compact form of this id without its name and release, which `x_GetSynonyms` adds to the
    /// synonyms of an id with a version; `None` for an id that has neither or no version.
    pub(crate) fn nameless(&self) -> Option<Vec<u8>> {
        let alternative = self.alternative.filter(|_| self.named)?;
        self.version?;
        let mut form = vec![self.tree];
        textseq_fields_key(
            alternative,
            Some(self.accession),
            self.version,
            None,
            None,
            &mut CompactKey(&mut form),
        );
        Some(form)
    }
}

/// The info that the packed handles without a version of every accession with one prefix (without
/// case) and number of digits share in a tree (`mask_info_key`; the packed tree's `TKey`): where one
/// exists, `FindReverseMatch` of an id of another such accession makes that one's handle too.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct PackedInfo {
    tree: u8,
    prefix: [u8; 7],
    prefix_len: u8,
    digits: u8,
}

impl AccessionForm<'_> {
    /// Whether the handle packs and has no version.
    pub(crate) fn is_versionless(&self) -> bool {
        self.packs() && self.version.is_none()
    }

    /// The compact form of the accession alone, where that packs.
    pub(crate) fn versionless(&self) -> Option<Vec<u8>> {
        textseq_packed_split(self.accession)?;
        let mut form = vec![self.tree];
        textseq_fields_key(
            self.tree,
            Some(self.accession),
            None,
            None,
            None,
            &mut CompactKey(&mut form),
        );
        Some(form)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328
    /// The info of [`Self::versionless`].
    pub(crate) fn versionless_info(&self) -> Option<PackedInfo> {
        let (prefix_len, digits) = textseq_packed_split(self.accession)?;
        let mut prefix = [0; 7];
        prefix[..prefix_len].copy_from_slice(&self.accession[..prefix_len]);
        Some(PackedInfo {
            tree: self.tree,
            prefix,
            prefix_len: prefix_len as u8,
            digits: digits as u8,
        })
    }
}

/// The next byte of a compact form ([`AccessionForm::of`]).
fn take_byte(rest: &mut &[u8]) -> Option<u8> {
    let (&byte, after) = rest.split_first()?;
    *rest = after;
    Some(byte)
}

/// The next number of a compact form ([`CompactKey`]'s LEB128).
fn take_leb128(rest: &mut &[u8]) -> Option<u64> {
    let (mut value, mut shift) = (0u64, 0);
    loop {
        let byte = take_byte(rest)?;
        value |= u64::from(byte & 0x7f).checked_shl(shift)?;
        if byte < 0x80 {
            return Some(value);
        }
        shift += 7;
    }
}

/// The next `push_opt_i32`'s number (zigzag-coded).
fn take_i32(rest: &mut &[u8]) -> Option<i32> {
    let coded = take_leb128(rest)? as u32;
    Some((coded >> 1) as i32 ^ -((coded & 1) as i32))
}

/// The next `push_bytes`' or `push_lower`'s bytes.
fn take_bytes<'f>(rest: &mut &'f [u8]) -> Option<&'f [u8]> {
    let length = usize::try_from(take_leb128(rest)?).ok()?;
    let (bytes, after) = rest.split_at_checked(length)?;
    *rest = after;
    Some(bytes)
}

/// The next optional field, read by `take` where it is present.
fn take_opt<'f, T>(
    rest: &mut &'f [u8],
    take: impl FnOnce(&mut &'f [u8]) -> Option<T>,
) -> Option<Option<T>> {
    match take_byte(rest)? {
        0 => Some(None),
        _ => take(rest).map(Some),
    }
}

/// `m_Packed` of the handle (0: the id has an info of its own). `CSeq_id_Handle::operator<` orders
/// handles by one less than `m_Packed`, as an unsigned number ([`mask_handle_order`]), then by the
/// info's address; `CSeq_loc::Add` with `fMerge_All` and `fSort` puts the ranges of each handle
/// together in that order (Seq_loc.cpp:4278, 4547-4596, 4641-4692, 5011-5021). Two different
/// handles with the same `m_Packed` (both 0 included) are ordered by address, which no pure
/// function knows.
pub(crate) fn mask_handle_packed(id: &ParsedSeqId) -> i64 {
    match id {
        ParsedSeqId::Gi(gi) => *gi,
        ParsedSeqId::General(dbtag) => match &dbtag.tag {
            // CSeq_id_General_Id_Info::Pack (seq_id_tree.cpp:2156-2169), TPacked = Int8
            ObjectId::Id(tag) => {
                let tag = i64::from(*tag);
                if tag <= 0 {
                    tag - 1
                } else {
                    tag
                }
            }
            // CSeq_id_General_Str_Info::Parse / Pack (seq_id_tree.cpp:2262-2335), at least 3 digits
            ObjectId::Str(text) => match general_str_packed_split(text) {
                Some((prefix_len, digits)) => {
                    let number = parse_digits(&text[prefix_len..prefix_len + digits]);
                    if number <= 0 {
                        number - 1
                    } else {
                        number
                    }
                }
                None => 0,
            },
        },
        _ => match id.textseq() {
            Some(text) if text.name.is_none() && text.release.is_none() => {
                match text
                    .accession
                    .as_ref()
                    .and_then(|acc| textseq_packed_split(acc).map(|split| (acc, split)))
                {
                    Some((acc, (prefix_len, digits))) => {
                        parse_digits(&acc[prefix_len..prefix_len + digits])
                    }
                    None => 0,
                }
            }
            _ => 0,
        },
    }
}

/// The position of a handle in `CSeq_id_Handle::operator<` among handles of different `m_Packed`:
/// one less than `m_Packed`, as an unsigned number (`TUintId`, 64 bits), so an unpacked handle (0)
/// comes last.
pub(crate) fn mask_handle_order(packed: i64) -> u64 {
    (packed as u64).wrapping_sub(1)
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:300-313 (the Seq-id of a
// handle: its info's own, or the one its packed number and case variant give back)
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:736-786 (a case variant has
// one bit per letter of the info's Seq-id, at most 64: `TVariant` is `Uint8`)
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:938-966, 1022-1029 (a packed
// Textseq-id is made again with the info's alternative and the accession's case; a plain one is
// the info's Seq-id with the accession's case only), 1934-1950 (a local string id), 2172-2181,
// 2338-2357, 2466-2481 (a general id: the database, then a string tag), 3408-3463 (a PDB id: the
// variant of `CSeq_id_PDB_Info::Normalize` gives back the molecule's case, `chain` and `chain-id`)
/// `CSeq_id_Handle::GetSeqId()` of the handle that `CSeq_id_Handle::GetHandle` of the id gives when the
/// handle's info was made from `first` (the two share the info: [`mask_info_key`], or the `giim`
/// tree's [`GiimTree::made_from`]): the Seq-id that `AsString()` writes and the masking tools'
/// `seqloc_*` and `maskinfo_*` writers print. The info keeps `first`;
/// the handle's case variant gives back the case of `id`'s first 64 letters where the tree keeps
/// one:
/// - a local string id; a general id's database, then its string tag;
/// - a Textseq-id's accession only (a name keeps `first`'s case); a packed one (accession only)
///   takes `first`'s alternative (GenBank, EMBL and DDBJ are one tree);
/// - a PDB id as a whole (molecule case, `chain-id`, release date) but for its `chain`, the
///   normalized one ([`pdb_handle_seq_id`]);
/// - nothing of a patent or a `giim` id (`first` as it is); gi, gibbsq, gibbmt and local integer
///   ids are their number.
pub(crate) fn handle_seq_id(first: &ParsedSeqId, id: &ParsedSeqId) -> ParsedSeqId {
    match (first, id) {
        (ParsedSeqId::Local(ObjectId::Str(text)), ParsedSeqId::Local(ObjectId::Str(own))) => {
            let mut text = text.clone();
            restore_case(&mut [&mut text], &[own]);
            ParsedSeqId::Local(ObjectId::Str(text))
        }
        (ParsedSeqId::General(dbtag), ParsedSeqId::General(own)) => {
            let mut dbtag = dbtag.clone();
            match (&mut dbtag.tag, &own.tag) {
                (ObjectId::Str(text), ObjectId::Str(own_text)) => {
                    restore_case(&mut [&mut dbtag.db, text], &[&own.db, own_text]);
                }
                _ => restore_case(&mut [&mut dbtag.db], &[&own.db]),
            }
            ParsedSeqId::General(dbtag)
        }
        (ParsedSeqId::Patent(_) | ParsedSeqId::Giim(_), _) => first.clone(),
        (_, ParsedSeqId::Pdb(own)) => ParsedSeqId::Pdb(pdb_handle_seq_id(own)),
        _ => match (first.textseq(), id.textseq()) {
            (Some(text), Some(own)) => {
                let mut out = first.clone();
                let target = out.textseq_mut().expect("a Textseq-id");
                if textseq_packs(own) {
                    *target = own.clone();
                } else if let (Some(accession), Some(own)) =
                    (target.accession.as_mut(), own.accession.as_ref())
                {
                    debug_assert_eq!(text.accession.as_ref().map(Vec::len), Some(own.len()));
                    restore_case(&mut [accession], &[own]);
                }
                out
            }
            _ => id.clone(),
        },
    }
}

/// Whether `AsString()` of `id`'s handle writes `id`'s FASTA text whatever Seq-id of the handle
/// made its info (`handle_seq_id`): false where the info's Seq-id shows through, namely a GenBank,
/// EMBL or DDBJ accession that packs (the alternative), a Textseq-id name with a letter, a patent
/// country or number with a letter, and more than 64 letters in a local string id, a general id's
/// database and string tag, or a Textseq-id's accession (the case variant's 64 bits). A `giim` id's
/// text is its number.
pub(crate) fn handle_fasta_is_own(id: &ParsedSeqId) -> bool {
    let letters = |text: &[u8]| text.iter().filter(|c| c.is_ascii_alphabetic()).count();
    match id {
        ParsedSeqId::Local(ObjectId::Str(text)) => letters(text) <= VARIANT_LETTERS,
        ParsedSeqId::General(dbtag) => {
            let tag = match &dbtag.tag {
                ObjectId::Str(text) => letters(text),
                ObjectId::Id(_) => 0,
            };
            letters(&dbtag.db) + tag <= VARIANT_LETTERS
        }
        ParsedSeqId::Patent(patent) => {
            let number = match &patent.cit.id {
                PatentNumber::Number(number) | PatentNumber::AppNumber(number) => number,
            };
            letters(&patent.cit.country) + letters(number) == 0
        }
        _ => match id.textseq() {
            Some(text) if textseq_packs(text) => !matches!(
                id,
                ParsedSeqId::Genbank(_) | ParsedSeqId::Embl(_) | ParsedSeqId::Ddbj(_)
            ),
            Some(text) => {
                text.name.as_deref().is_none_or(|name| letters(name) == 0)
                    && text
                        .accession
                        .as_deref()
                        .is_none_or(|acc| letters(acc) <= VARIANT_LETTERS)
            }
            None => true,
        },
    }
}

/// The letters a case variant covers (`CSeq_id_Handle::TVariant` = `Uint8`, one bit each).
const VARIANT_LETTERS: usize = 64;

/// `s_RestoreCaseVariant` of `s_ParseCaseVariant`: the first 64 letters of `to` (its strings in
/// order) take the case of the same letters of `from` (equal to `to` but for case).
fn restore_case(to: &mut [&mut Vec<u8>], from: &[&Vec<u8>]) {
    let mut left = VARIANT_LETTERS;
    for (to, from) in to.iter_mut().zip(from) {
        for (c, &own) in to.iter_mut().zip(from.iter()) {
            if left == 0 {
                return;
            }
            if c.is_ascii_alphabetic() {
                *c = own;
                left -= 1;
            }
        }
    }
}

/// Whether a Textseq-id packs (`FindOrCreate`): an accession only that `ParseAcc` takes.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1165-1185
pub(crate) fn textseq_packs(text: &TextseqId) -> bool {
    text.name.is_none()
        && text.release.is_none()
        && text
            .accession
            .as_deref()
            .is_some_and(|acc| textseq_packed_split(acc).is_some())
}

/// The prefix of the accession of `text` when its handle is packed (`textseq_packs`), which
/// `GoodPrefix` compares other accessions with.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:824-880
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:440-442
pub(crate) fn textseq_pack_prefix(text: &TextseqId) -> Option<&[u8]> {
    if text.name.is_some() || text.release.is_some() {
        return None;
    }
    let acc = text.accession.as_deref()?;
    textseq_packed_split(acc).map(|(prefix_len, _)| &acc[..prefix_len])
}

/// Whether the handle of the accession of the text Seq-id `id` alone, of any version, is packed
/// ([`mask_handle_packed`]), whatever else `id` holds.
pub(crate) fn accession_packs(id: &ParsedSeqId) -> bool {
    id.textseq()
        .and_then(|text| text.accession.as_deref())
        .is_some_and(|accession| textseq_packed_split(accession).is_some())
}

/// The tree and upper-case accession of a text Seq-id whose handle is not packed and has an
/// accession, which NCBI's text tree keeps by its accession (`m_ByAcc`).
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1200
pub(crate) fn unpacked_accession(id: &ParsedSeqId) -> Option<(u8, Box<[u8]>)> {
    unpacked_accession_as_given(id)
        .map(|(tree, accession)| (tree, accession.to_ascii_uppercase().into_boxed_slice()))
}

/// `unpacked_accession` of the Seq-id whose handle key ([`mask_handle_key_into`]) is `key`: the
/// tree and the accession in lower case (as the key keeps it), where the key is a text Seq-id's
/// whose handle is not packed and that has an accession.
pub(crate) fn unpacked_accession_of_key(key: &[u8]) -> Option<(u8, &[u8])> {
    let (&tree, body) = key.split_first()?;
    if !TEXT_TREES.contains(&tree) {
        return None;
    }
    // `textseq_fields_key`'s plain form: `L`, the alternative, then the accession present.
    let [b'L', _, 1, accession @ ..] = body else {
        return None;
    };
    let (length, accession) = accession.split_first_chunk::<4>()?;
    let length = usize::try_from(u32::from_le_bytes(*length)).ok()?;
    accession.get(..length).map(|accession| (tree, accession))
}

/// `unpacked_accession` with the accession in its own letter case.
fn unpacked_accession_as_given(id: &ParsedSeqId) -> Option<(u8, &[u8])> {
    let text = id.textseq()?;
    if textseq_packs(text) {
        return None;
    }
    Some((handle_tree(id), text.accession.as_deref()?))
}

/// The handle trees of the text Seq-ids (`handle_tree`): GenBank (with EMBL and DDBJ), PIR,
/// Swiss-Prot, other, PRF, TPA GenBank, TPA EMBL, TPA DDBJ, gpipe and named annotation track.
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:244-275
pub(crate) const TEXT_TREES: [u8; 10] = [4, 6, 7, 9, 13, 15, 16, 17, 18, 19];

/// The unpacked accessions of NCBI's text trees (`unpacked_accession`) that the handles made so
/// far hold, sorted by tree and upper-case accession: what decides whether a tree's `FindMatch` of
/// a packed accession goes to that tree's accessions alone and returns ([`blocks`]), which skips
/// a `pir` or `prf` accession's match to an id of that name and nothing else (`eOnlyName`). The
/// owner of that rule for makeblastdb's titles (`writedb::asn_defline`) and the scope's weak
/// keys (`seqid::relation::weak_keys_with`), and of a loaded sequence's find
/// (`seqid::relation::loaded_find`), which asks it of the sequence's own handles where the run's
/// are not known (line RG-KB item 12i-d).
///
/// [`blocks`]: UnpackedAccessions::blocks
///
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1460
/// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:440-442, 524
///
/// Each accession keeps the moment of its first note ([`add_ids`], counted by [`now`]), so that a
/// lookup can see the handles as they were at an earlier moment ([`blocks_until`]).
///
/// [`add_ids`]: UnpackedAccessions::add_ids
/// [`now`]: UnpackedAccessions::now
/// [`blocks_until`]: UnpackedAccessions::blocks_until
///
/// A set can keep some trees alone ([`in_trees`]): a tree's accessions block only that tree's
/// name match, which finds only an id of that tree with a name and nothing else, so a caller
/// whose data sources hold none in a tree needs none of its accessions.
///
/// [`in_trees`]: UnpackedAccessions::in_trees
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct UnpackedAccessions {
    /// By tree (sorted, one entry per tree): each upper-case accession with the moment of its
    /// first note. A note adds only the accessions not yet held, so that a repeated one costs a
    /// lookup and not a pass over the set.
    held: Vec<(u8, BTreeMap<Box<[u8]>, u32>)>,
    /// The notes so far (`add_ids`).
    notes: u32,
    /// The trees (bit `1 << tree`) whose accessions the set keeps ([`in_trees`]); the others'
    /// are not held, at the start or at a note.
    ///
    /// [`in_trees`]: UnpackedAccessions::in_trees
    trees: u32,
}

impl UnpackedAccessions {
    /// The set of the trees and accessions `held` (`unpacked_accession`), in any order.
    pub(crate) fn of(held: impl IntoIterator<Item = (u8, Box<[u8]>)>) -> Self {
        Self::in_trees(u32::MAX, held)
    }

    /// [`of`] that keeps the accessions of the trees `trees` alone (bit `1 << tree`), from
    /// `held` and from every later note ([`add_ids`]): of the trees where the caller's data
    /// sources hold an id with a name and nothing else (`relation::ScopeIndex::only_name_trees`),
    /// the only trees whose accessions can block one of their lookups.
    ///
    /// [`of`]: UnpackedAccessions::of
    /// [`add_ids`]: UnpackedAccessions::add_ids
    pub(crate) fn in_trees(trees: u32, held: impl IntoIterator<Item = (u8, Box<[u8]>)>) -> Self {
        let mut set = UnpackedAccessions {
            held: Vec::new(),
            notes: 0,
            trees,
        };
        for (tree, accession) in held {
            if set.keeps(tree) {
                set.tree_mut(tree).entry(accession).or_insert(0);
            }
        }
        set
    }

    /// The set of the unpacked accessions of the Seq-ids `ids`.
    #[cfg(test)]
    pub(crate) fn of_ids<'i>(ids: impl IntoIterator<Item = &'i ParsedSeqId>) -> Self {
        Self::of(ids.into_iter().filter_map(unpacked_accession))
    }

    /// Whether the set keeps the accessions of the tree `tree` ([`in_trees`]).
    ///
    /// [`in_trees`]: UnpackedAccessions::in_trees
    pub(crate) fn keeps(&self, tree: u8) -> bool {
        1u32.checked_shl(u32::from(tree))
            .is_some_and(|bit| self.trees & bit != 0)
    }

    /// Adds the unpacked accessions of the Seq-ids `ids` (handles made since) at a new moment.
    /// One held already keeps the moment of its first note: a lookup at any moment since sees it.
    /// The ids of a tree that the set does not keep add nothing (their tree is asked first).
    pub(crate) fn add_ids<'i>(&mut self, ids: impl IntoIterator<Item = &'i ParsedSeqId>) {
        self.notes = self.notes.saturating_add(1);
        let moment = self.notes;
        for id in ids {
            if !self.keeps(handle_tree(id)) {
                continue;
            }
            let Some((tree, accession)) = unpacked_accession_as_given(id) else {
                continue;
            };
            let held = self.tree_mut(tree);
            if accession.iter().any(u8::is_ascii_lowercase) {
                held.entry(accession.to_ascii_uppercase().into_boxed_slice())
                    .or_insert(moment);
            } else if !held.contains_key(accession) {
                held.insert(accession.into(), moment);
            }
        }
    }

    /// The accessions of the tree `tree`, added where it holds none yet.
    fn tree_mut(&mut self, tree: u8) -> &mut BTreeMap<Box<[u8]>, u32> {
        let at = match self.held.binary_search_by_key(&tree, |&(t, _)| t) {
            Ok(at) => at,
            Err(at) => {
                self.held.insert(at, (tree, BTreeMap::new()));
                at
            }
        };
        &mut self.held[at].1
    }

    /// The moment now: a lookup at it sees every note so far ([`blocks_until`]).
    ///
    /// [`blocks_until`]: UnpackedAccessions::blocks_until
    pub(crate) fn now(&self) -> u32 {
        self.notes
    }

    /// Whether the tree `tree` holds an unpacked accession that starts with `prefix` in any
    /// letter case: the first accession of the tree at or after `prefix` (`m_ByAcc.lower_bound`,
    /// a map in `PNocase` order) is one (`GoodPrefix`). In a lexical order of the letters' one
    /// case those that start with `prefix` follow it at once, so the first one tells.
    pub(crate) fn blocks(&self, tree: u8, prefix: &[u8]) -> bool {
        self.blocks_until(tree, prefix, u32::MAX)
    }

    /// [`blocks`] with the accessions noted by the moment `moment` ([`now`]): the tree's state
    /// at a lookup then. Those that start with `prefix` follow one another, so any of them noted
    /// by then is the first one at or after `prefix` of that state.
    ///
    /// [`blocks`]: UnpackedAccessions::blocks
    /// [`now`]: UnpackedAccessions::now
    pub(crate) fn blocks_until(&self, tree: u8, prefix: &[u8], moment: u32) -> bool {
        let upper;
        let prefix = if prefix.iter().any(u8::is_ascii_lowercase) {
            upper = prefix.to_ascii_uppercase();
            &upper[..]
        } else {
            prefix
        };
        let Ok(at) = self.held.binary_search_by_key(&tree, |&(t, _)| t) else {
            return false;
        };
        self.held[at]
            .1
            .range::<[u8], _>((Bound::Included(prefix), Bound::Unbounded))
            .take_while(|(accession, _)| accession.starts_with(prefix))
            .any(|(_, &noted)| noted <= moment)
    }
}

/// The handle's tree (`CSeq_id_Which_Tree::Initialize`, seq_id_tree.cpp:244-275): the alternative,
/// with GenBank, EMBL and DDBJ in the GenBank tree.
pub(crate) fn handle_tree(id: &ParsedSeqId) -> u8 {
    match id {
        ParsedSeqId::Embl(_) | ParsedSeqId::Ddbj(_) => {
            ParsedSeqId::Genbank(TextseqId::default()).alternative()
        }
        _ => id.alternative(),
    }
}

/// `CSeq_id_Textseq_Info::ParseAcc` (seq_id_tree.cpp:824-880): `Some((prefix length, digits))`
/// when the accession packs: the trailing run of digits must hold a non-zero digit, have 2-12
/// digits, at most 9 from its first non-zero digit, and the prefix before it must be at most 4
/// characters and at most twice the digit count (the `prefix_len == 3` branch at 851 sits after
/// `prefix_len <= 4` and never runs). With more than 6 digits and leading zeros, the zeros
/// beyond 6 move into the prefix, which must then be at most 7 characters.
fn textseq_packed_split(acc: &[u8]) -> Option<(usize, usize)> {
    let len = acc.len();
    let mut prefix_len = len;
    let mut most_significant = None;
    while prefix_len > 0 {
        prefix_len -= 1;
        let c = acc[prefix_len];
        if (b'1'..=b'9').contains(&c) {
            most_significant = Some(prefix_len);
        } else if c != b'0' {
            prefix_len += 1;
            break;
        }
    }
    let most_significant = most_significant?;
    let mut acc_digits = len - prefix_len;
    let real_digits = len - most_significant;
    if !(2..=12).contains(&acc_digits)
        || real_digits > 9
        || acc_digits * 2 < prefix_len
        || prefix_len > 4
    {
        return None;
    }
    if acc_digits > 6 && real_digits < acc_digits {
        acc_digits = real_digits.max(6);
        prefix_len = len - acc_digits;
    }
    (prefix_len <= 7).then_some((prefix_len, acc_digits))
}

/// `CSeq_id_General_Str_Info::Parse` (seq_id_tree.cpp:2262-2320) with `kMinGeneralStrDigits`
/// (2530): `Some((prefix length, digits))` when the string tag packs.
fn general_str_packed_split(text: &[u8]) -> Option<(usize, usize)> {
    let len = text.len();
    let (mut prefix_len, mut str_digits) = (len, 0usize);
    let (mut cur_digits, mut total_digits) = (0usize, 0usize);
    let mut i = len as isize;
    while i >= 0 {
        i -= 1;
        let c = if i < 0 { 0 } else { text[i as usize] };
        if c.is_ascii_digit() {
            total_digits += 1;
            cur_digits += 1;
        } else {
            if str_digits == 0 || cur_digits > str_digits + 2 {
                str_digits = cur_digits;
                prefix_len = (i + 1) as usize;
            }
            cur_digits = 0;
        }
    }
    if str_digits > 9 {
        prefix_len += str_digits - 9;
        total_digits += str_digits - 9;
        str_digits = 9;
    }
    if str_digits * 3 < total_digits * 2 || str_digits < 3 {
        return None;
    }
    Some((prefix_len, str_digits))
}

fn parse_digits(digits: &[u8]) -> i64 {
    digits
        .iter()
        .fold(0i64, |n, &c| n * 10 + i64::from(c - b'0'))
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3408-3464
/// The PDB id that `CSeq_id_PDB_Info::Normalize` keys the tree with:
/// `None` for an id with a release date that does not normalize, which is kept as it is; any other
/// id loses its date, gets the molecule's 2nd-4th characters in upper case when the molecule has a
/// lower-case letter, `chain_id` from `chain` (as a `char`) and `chain` from `chain_id[0]` (a
/// signed char) when one of them is set (`chain` only for a 1-character `chain_id`). The tree
/// compares the results with `Equals` (values and set flags; 3502-3523).
pub(crate) fn pdb_normalized(pdb: &PdbSeqId) -> Option<PdbSeqId> {
    let date_packs = match &pdb.rel {
        None => true,
        Some(Date::Std(date)) => pdb_date_normalizes(date),
        Some(Date::Str(_)) => false,
    };
    if !date_packs {
        return None;
    }
    let has_chain = pdb.chain.is_some() || pdb.chain_id.as_ref().is_some_and(|c| c.len() == 1);
    let has_chain_id = pdb.chain_id.is_some() || pdb.chain.is_some();
    let need_upcase = pdb.mol.iter().any(u8::is_ascii_lowercase);
    if pdb.rel.is_none()
        && !need_upcase
        && pdb.chain.is_some() == has_chain
        && pdb.chain_id.is_some() == has_chain_id
    {
        return Some(pdb.clone());
    }
    let mut mol = pdb.mol.clone();
    if need_upcase {
        mol.iter_mut()
            .skip(1)
            .take(3)
            .for_each(u8::make_ascii_uppercase);
    }
    let chain_id = has_chain_id.then(|| {
        pdb.chain_id
            .clone()
            .unwrap_or_else(|| vec![pdb.chain.unwrap_or(0) as u8])
    });
    let chain = has_chain.then(|| {
        chain_id
            .as_ref()
            .and_then(|c| c.first())
            .map_or(0, |&c| i32::from(c as i8))
    });
    Some(PdbSeqId {
        mol,
        chain,
        rel: None,
        chain_id,
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3293-3346
/// The Seq-id of the handle of the PDB id `pdb` (`CSeq_id_Handle::GetSeqId()`, which
/// `GetPackedSeqId` makes from the normalized id, [`pdb_normalized`]): the members that `pdb`
/// lacks are unset again and its molecule's case and release date come back, so the handle's
/// Seq-id is `pdb` but for `chain`, the normalized one where `pdb` has a `chain`: a `chain` outside
/// -128..=127 without a `chain-id` (the chain's low byte read back as a signed char), or a
/// `chain` that is not `chain-id[0]` of an id that `Normalize` builds anew (a lower-case molecule
/// letter, or a release date). The object manager looks the handle's Seq-id up, so a database whose stored id is
/// `pdb` does not serve it where that differs (`ParsedSubject::scope_finds_none`).
pub(crate) fn pdb_handle_seq_id(pdb: &PdbSeqId) -> PdbSeqId {
    let mut handle = pdb.clone();
    if let (Some(chain), Some(normalized)) = (handle.chain.as_mut(), pdb_normalized(pdb)) {
        *chain = normalized.chain.unwrap_or(*chain);
    }
    handle
}

/// The key of a PDB id: the normalized id ([`pdb_normalized`]), or the id as it is (with its
/// release date) where the date does not normalize.
fn push_pdb_normalized(key: &mut impl KeySink, pdb: &PdbSeqId) {
    let Some(normalized) = pdb_normalized(pdb) else {
        key.push(b'R');
        push_bytes(key, &pdb.mol);
        push_opt_i32(key, pdb.chain);
        if let Some(rel) = &pdb.rel {
            push_date(key, rel);
        }
        push_opt_bytes(key, pdb.chain_id.as_deref());
        return;
    };
    key.push(b'N');
    push_bytes(key, &normalized.mol);
    push_opt_i32(key, normalized.chain);
    push_opt_bytes(key, normalized.chain_id.as_deref());
}

/// `CSeq_id_PDB_Info::x_NormalizeDate` (seq_id_tree.cpp:3381-3405): year 1-4095, month 1-15,
/// day 1-31, hour 0-30, minute and second 0-62, no season.
fn pdb_date_normalizes(date: &DateStd) -> bool {
    let in_range =
        |value: Option<i32>, low: i32, high: i32| value.is_none_or(|v| (low..=high).contains(&v));
    (1..=4095).contains(&date.year)
        && in_range(date.month, 1, 15)
        && in_range(date.day, 1, 31)
        && date.season.is_none()
        && in_range(date.hour, 0, 30)
        && in_range(date.minute, 0, 62)
        && in_range(date.second, 0, 62)
}

fn push_object_handle_body(key: &mut impl KeySink, db: Option<&[u8]>, tag: ObjectTagRef<'_>) {
    if let Some(db) = db {
        push_lower(key, db);
    }
    match tag {
        ObjectTagRef::Id(id) => {
            key.push(b'i');
            key.int32(id);
        }
        ObjectTagRef::Str(text) => {
            key.push(b's');
            push_lower(key, text);
        }
    }
}

fn push_date(key: &mut impl KeySink, date: &Date) {
    match date {
        Date::Str(text) => {
            key.push(b's');
            push_bytes(key, text);
        }
        Date::Std(d) => {
            key.push(b'd');
            key.extend_from_slice(&d.year.to_le_bytes());
            push_opt_i32(key, d.month);
            push_opt_i32(key, d.day);
            push_opt_bytes(key, d.season.as_deref());
            push_opt_i32(key, d.hour);
            push_opt_i32(key, d.minute);
            push_opt_i32(key, d.second);
        }
    }
}

fn push_bytes(key: &mut impl KeySink, bytes: &[u8]) {
    key.length(bytes.len());
    key.extend_from_slice(bytes);
}

/// `push_bytes` of the bytes in lower case (ASCII).
fn push_lower(key: &mut impl KeySink, bytes: &[u8]) {
    key.length(bytes.len());
    key.extend_lower(bytes);
}

/// `push_opt_bytes` of the bytes in lower case (ASCII).
fn push_opt_lower(key: &mut impl KeySink, bytes: Option<&[u8]>) {
    match bytes {
        None => key.push(0),
        Some(bytes) => {
            key.push(1);
            push_lower(key, bytes);
        }
    }
}

fn push_opt_bytes(key: &mut impl KeySink, bytes: Option<&[u8]>) {
    match bytes {
        None => key.push(0),
        Some(bytes) => {
            key.push(1);
            push_bytes(key, bytes);
        }
    }
}

fn push_opt_i32(key: &mut impl KeySink, value: Option<i32>) {
    match value {
        None => key.push(0),
        Some(value) => {
            key.push(1);
            key.int32(value);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2926-2964
/// NCBI's `CSeq_id_Giim_Tree` ([`TreeHandle::Giim`]): the live handles of each `giim` number, in
/// the order they were made, each with the Giimport-id it was made from (`GetSeqId()` of the
/// info). The one model of the tree: `makeblastdb`'s mask ranges (`writedb::mask_data::range_set`)
/// and the object manager's index and attach of a PSSM query (`objmgr::annot_index`)
/// keep their handles in it and drop each one when the last thing holding it goes.
#[derive(Clone, Debug, Default)]
pub(crate) struct GiimTree {
    lists: HashMap<i32, Vec<(usize, GiimportId)>>,
    made: usize,
}

impl GiimTree {
    /// `x_FindInfo`: the first live handle whose Giimport-id is not `Equals` to `id`.
    pub(crate) fn find(&self, id: &GiimportId) -> Option<usize> {
        self.lists
            .get(&id.id)?
            .iter()
            .find(|(_, made_from)| made_from != id)
            .map(|(handle, _)| *handle)
    }

    /// `FindOrCreate`: the handle, and whether it is new.
    pub(crate) fn find_or_create(&mut self, id: &GiimportId) -> (usize, bool) {
        if let Some(handle) = self.find(id) {
            return (handle, false);
        }
        self.made += 1;
        self.lists
            .entry(id.id)
            .or_default()
            .push((self.made, id.clone()));
        (self.made, true)
    }

    /// The Giimport-id the handle was made from.
    pub(crate) fn made_from(&self, number: i32, handle: usize) -> &GiimportId {
        let list = &self.lists[&number];
        &list
            .iter()
            .find(|(h, _)| *h == handle)
            .expect("a live handle")
            .1
    }

    /// `x_Unindex` of a handle that nothing holds any more.
    pub(crate) fn drop_handle(&mut self, number: i32, handle: usize) {
        if let Some(list) = self.lists.get_mut(&number) {
            list.retain(|(h, _)| *h != handle);
            if list.is_empty() {
                self.lists.remove(&number);
            }
        }
    }
}

#[cfg(test)]
#[path = "mask_handle_tests.rs"]
mod tests;
