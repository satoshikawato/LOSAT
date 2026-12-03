//! A Seq-entry as NCBI's object manager adds it to the scope (`AddTopLevelSeqEntry`): a PSSM's query
//! entry, or an object of makeblastdb's ASN.1 input; a Bioseq, or a Bioseq-set with its members at
//! any depth. The TSE is made with every object's
//! information (phase C: a Bioseq-set makes its members, then its own annotations), then attached
//! (each Bioseq-set's integer id and each Bioseq's Seq-ids, which NCBI keeps once per TSE), then
//! its annotations are indexed (phase I: a Bioseq-set's own annotations, then its members').
//!
//! NCBI reference (598d8ae6): c++/src/objmgr/bioseq_set_info.cpp:246-264 (phase C of a set)
//! NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:150-167 (the TSE is made, then attached)
//! NCBI reference (598d8ae6): c++/src/objmgr/bioseq_set_info.cpp:139-154 (attach of a set)
//! NCBI reference (598d8ae6): c++/src/objmgr/bioseq_set_info.cpp:564-570 (phase I of a set)

use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::hash_map::Entry;

use super::range::{Handle, LiveHandles};
use super::view::{mandatory, V};
use super::{RefElement, Refusal, Stop};
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::pssm::SeqEntry;
use crate::seqid::ParsedSeqId;

/// The TSE of a Seq-entry: its annotations in phase I's order, phase C's order of what it
/// makes, and what attaches, in NCBI's order.
pub(super) struct Tse<'a> {
    pub(super) annots: Vec<V<'a>>,
    /// What phase C makes, in its order.
    pub(super) construction: Vec<Made>,
    attach: Vec<Attach<'a>>,
    /// makeblastdb's walks of its object before the object joins the scope (`of_object`) read an
    /// element stated as `NULL`: a member of a Bioseq-set (`Parentize`), or a descriptor that the
    /// check for `Unverified` reads (`unverified_reads_null`; probe D3c-6a y03, y10b; y14: one
    /// after the first `Unverified` user object is read when the title is made,
    /// `writedb::asn_source`). The object then never joins it.
    pub(super) walk_reads_null: bool,
    /// Whether any Bioseq or Bioseq-set descriptor in the entry carries an `AutodefOptions`
    /// `User-object` (case-insensitive `type` string).
    pub(super) has_autodef: bool,
}

/// What phase C makes: a Bioseq's Seq-id handles (`CBioseq_Info::m_Id`, bioseq_info.cpp:300-307),
/// at its place in `Tse::attach`, or an annotation's information, at its place in `Tse::annots`;
/// or the element stated as `NULL` that it dereferences there (a member of a Bioseq-set, a Seq-id
/// of a Bioseq or an annotation: `CCoreException::eNullPtr`), where phase C, and the walk, stop.
#[derive(Clone, Copy, Debug)]
pub(super) enum Made {
    Bioseq(usize),
    Annot(usize),
    Null,
}

/// One object that attaches to the TSE.
enum Attach<'a> {
    /// An annotation, at its place in `Tse::annots`: its name is read (`x_UpdateName`).
    Annot(usize),
    /// A Bioseq-set's `id`, when it is an integer.
    SetId(i64),
    /// A Bioseq's Seq-ids.
    Bioseq(Vec<&'a ParsedSeqId>),
}

/// A Bioseq-set being walked (`Tse::add_set`): its members and the next one, and its own
/// annotations (phase C makes them after the members).
struct SetWalk<'a> {
    members: Option<V<'a>>,
    next: usize,
    own: Vec<Made>,
}

impl<'a> Tse<'a> {
    /// The TSE of `entry`.
    pub(super) fn of(entry: &'a SeqEntry) -> Self {
        let mut tse = Tse {
            annots: Vec::new(),
            construction: Vec::new(),
            attach: Vec::new(),
            walk_reads_null: false,
            has_autodef: false,
        };
        match entry {
            SeqEntry::Seq(query) => {
                let annots = query.annot.iter().flatten();
                let annots = annots.map(|annot| V::new(named::SEQ_ANNOT, annot));
                let mut construction = Vec::new();
                tse.add_bioseq(query.ids.iter().collect(), annots, &mut construction);
                tse.construction = construction;
            }
            SeqEntry::Set(set) => {
                let mut construction = Vec::new();
                tse.add_set(V::new(named::BIOSEQ_SET, set), &mut construction, false);
                tse.construction = construction;
            }
        }
        tse
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:413-435, 466-496
    /// The TSE of `object` as a reader read it (a Bioseq-set when `is_set`, else a Seq-entry), one
    /// of makeblastdb's input, in one walk with makeblastdb's own walks of it, which come before
    /// it joins the scope (`CSeqEntrySource`: the check for `Unverified`, `Parentize`;
    /// `walk_reads_null`).
    pub(super) fn of_object(object: V<'a>, is_set: bool) -> Self {
        let mut tse = Tse {
            annots: Vec::new(),
            construction: Vec::new(),
            attach: Vec::new(),
            walk_reads_null: false,
            has_autodef: false,
        };
        let mut construction = Vec::new();
        match if is_set {
            ("set", object)
        } else {
            object.choice()
        } {
            ("seq", bioseq) => {
                tse.add_member_bioseq(bioseq, &mut construction, true);
            }
            (_, set) => tse.add_set(set, &mut construction, true),
        }
        tse.construction = construction;
        tse
    }

    /// Adds a Bioseq of the Seq-ids `ids` and the annotations `annots`: phase C makes its Seq-id
    /// handles, then its annotations (`CBioseq_Info::x_SetObject`); the attach reads the
    /// annotations' names, then attaches the Seq-ids (`CBioseq_Info::x_TSEAttachContents`). Whether
    /// an element stated as `NULL` stopped phase C.
    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:202-212
    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_base_info.cpp:119-126, 151-160
    fn add_bioseq(
        &mut self,
        ids: Vec<&'a ParsedSeqId>,
        annots: impl Iterator<Item = V<'a>>,
        construction: &mut Vec<Made>,
    ) -> bool {
        let bioseq = construction.len();
        construction.push(Made::Null);
        let mut stopped = false;
        for annot in annots {
            if annot.is_null() {
                stopped = true;
                break;
            }
            construction.push(Made::Annot(self.annots.len()));
            self.attach.push(Attach::Annot(self.annots.len()));
            self.annots.push(annot);
        }
        construction[bioseq] = Made::Bioseq(self.attach.len());
        self.attach.push(Attach::Bioseq(ids));
        if stopped {
            construction.push(Made::Null);
        }
        stopped
    }

    /// Adds the set `set` (phase I's order of `annots` is the order of the walk: the set's own
    /// annotations, then its members; the attach reads a set's annotations' names, attaches its id,
    /// then its members); its phase C order (members, each Bioseq's Seq-ids before its
    /// annotations, then the set's own annotations) goes to `construction`, up to the first
    /// element stated as `NULL` that phase C dereferences (`Made::Null`). The sets inside it are
    /// walked from a list on the heap (`SetWalk`), to any depth the reader read. With `walk`
    /// (makeblastdb's object), the walk also reads what makeblastdb's walks read, to the end of
    /// the set where phase C stopped before, and ends at the first element stated as `NULL`
    /// among them (`walk_reads_null`).
    fn add_set(&mut self, set: V<'a>, construction: &mut Vec<Made>, walk: bool) {
        if walk {
            let w = set_walk_reads_null(set);
            if w != 0 {
                if w & WALK_NULL != 0 {
                    self.walk_reads_null = true;
                    return;
                }
                self.has_autodef = true;
            }
        }
        // Whether phase C goes on (it stops at an element stated as `NULL`).
        let mut making = true;
        let mut walks = vec![self.enter_set(set)];
        while let Some(walk_set) = walks.last_mut() {
            let Some(member) = walk_set
                .members
                .and_then(|members| members.item(walk_set.next))
            else {
                let done = walks.pop().expect("a set");
                if making {
                    construction.extend(done.own);
                }
                continue;
            };
            walk_set.next += 1;
            if member.is_null() {
                if making {
                    construction.push(Made::Null);
                }
                self.walk_reads_null = walk;
                return;
            }
            match member.choice() {
                ("seq", bioseq) if making => {
                    if self.add_member_bioseq(bioseq, construction, walk) {
                        if !walk || self.walk_reads_null {
                            return;
                        }
                        making = false;
                    }
                }
                ("seq", bioseq) => {
                    let w = unverified_reads_null(bioseq.get(member::bioseq::DESCR));
                    if w != 0 {
                        if w & WALK_NULL != 0 {
                            self.walk_reads_null = true;
                            return;
                        }
                        self.has_autodef = true;
                    }
                }
                (_, set) => {
                    if walk {
                        let w = set_walk_reads_null(set);
                        if w != 0 {
                            if w & WALK_NULL != 0 {
                                self.walk_reads_null = true;
                                return;
                            }
                            self.has_autodef = true;
                        }
                    }
                    let entered = match making {
                        true => self.enter_set(set),
                        false => SetWalk {
                            members: set.get(member::bioseq_set::SEQ_SET),
                            next: 0,
                            own: Vec::new(),
                        },
                    };
                    walks.push(entered);
                }
            }
        }
    }

    /// Adds the Bioseq `bioseq` as read (`add_bioseq`): phase C stops at a Seq-id stated as `NULL`
    /// (`Made::Null`) before it makes the Bioseq. Whether an element stated as `NULL` stopped
    /// phase C. With `walk` (makeblastdb's object), first the check for `Unverified` of its
    /// descriptors: one stated as `NULL` that it reads adds nothing (`walk_reads_null`).
    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:300-307
    fn add_member_bioseq(
        &mut self,
        bioseq: V<'a>,
        construction: &mut Vec<Made>,
        walk: bool,
    ) -> bool {
        let [ids, descr, annot] = bioseq.pick([
            member::bioseq::ID,
            member::bioseq::DESCR,
            member::bioseq::ANNOT,
        ]);
        if walk {
            let w = unverified_reads_null(descr);
            if w != 0 {
                if w & WALK_NULL != 0 {
                    self.walk_reads_null = true;
                    return true;
                }
                self.has_autodef = true;
            }
        }
        let ids = mandatory(ids);
        if ids.items().any(|id| id.is_null()) {
            construction.push(Made::Null);
            return true;
        }
        let ids = ids.items().map(V::seq_id).collect();
        let annots = annot.into_iter().flat_map(V::items);
        self.add_bioseq(ids, annots, construction)
    }

    /// The set `set` entered: its own annotations' names and its id attached, its own
    /// annotations added (phase C makes them after its members, up to the first stated as
    /// `NULL`), its members to walk.
    fn enter_set(&mut self, set: V<'a>) -> SetWalk<'a> {
        let mut own = Vec::new();
        for annot in set
            .get(member::bioseq_set::ANNOT)
            .into_iter()
            .flat_map(V::items)
        {
            if annot.is_null() {
                own.push(Made::Null);
                break;
            }
            own.push(Made::Annot(self.annots.len()));
            self.attach.push(Attach::Annot(self.annots.len()));
            self.annots.push(annot);
        }
        if let Some(id) = set.get(member::bioseq_set::ID) {
            if let ("id", number) = id.choice() {
                self.attach.push(Attach::SetId(number.int()));
            }
        }
        SetWalk {
            members: set.get(member::bioseq_set::SEQ_SET),
            next: 0,
            own,
        }
    }

    /// The number of objects that attach (Bioseq-set ids and Bioseqs).
    pub(super) fn objects(&self) -> usize {
        self.attach.len()
    }

    /// The Seq-ids of the Bioseq at `index` of the attach (`Made::Bioseq`).
    pub(super) fn bioseq_ids(&self, index: usize) -> &[&'a ParsedSeqId] {
        match &self.attach[index] {
            Attach::Bioseq(ids) => ids,
            Attach::SetId(_) | Attach::Annot(_) => unreachable!("phase C makes a Bioseq's handles"),
        }
    }

    /// The attach of the TSE's objects (`CTSE_Info::x_SetBioseq_setId`, `x_SetBioseqIds`): NCBI's
    /// exception of a Bioseq-set id or a Bioseq's Seq-id handle that the TSE has already, in one
    /// pass over a map of the handles. `ids` holds each Bioseq's handles (phase C, `Made::Bioseq`),
    /// `handles` the infos they were made from. `ids_known`: no other sequence is in NCBI's scope (a
    /// search of `-db`), so the first Seq-id of the entry with a handle made its info; else (the
    /// subjects of `-subject` came first) LOSAT refuses a message in which a subject's Seq-id may
    /// show through (`seqid::mask_handle::handle_fasta_is_own`).
    pub(super) fn attach(
        &self,
        ids: &[Vec<Handle>],
        handles: &LiveHandles<'_>,
        ids_known: bool,
    ) -> Result<(), Stop> {
        // Lookups only, never iterated: a fast hash, and room for every Seq-id of the Bioseqs at once.
        let mut set_ids = FxHashSet::default();
        let mut held: FxHashMap<&Handle, usize> =
            FxHashMap::with_capacity_and_hasher(ids.iter().map(Vec::len).sum(), Default::default());
        for (index, object) in self.attach.iter().enumerate() {
            match object {
                Attach::Annot(annot) => annot_name(self.annots[*annot])?,
                Attach::SetId(id) => {
                    if *id >= 0 && !set_ids.insert(*id) {
                        return Err(Stop::Exception(NcbiException::new(
                            SET_ID_DUPLICATE,
                            format!(" duplicate Bioseq_set id '{id}"),
                        )));
                    }
                }
                Attach::Bioseq(seq_ids) => {
                    for (&id, handle) in seq_ids.iter().zip(&ids[index]) {
                        let first = match held.entry(handle) {
                            Entry::Vacant(slot) => {
                                slot.insert(index);
                                continue;
                            }
                            Entry::Occupied(slot) => *slot.get(),
                        };
                        if !ids_known
                            && [first, index].iter().any(|&object| {
                                self.bioseq_ids(object)
                                    .iter()
                                    .any(|id| !crate::seqid::mask_handle::handle_fasta_is_own(id))
                            })
                        {
                            return Err(Stop::Refuse(Refusal::DuplicateIdInScope));
                        }
                        return Err(Stop::Exception(NcbiException::new(
                            BIOSEQ_ID_DUPLICATE,
                            format!(
                                "duplicate Bioseq id {} present in\n  seq1: {}\n  seq2: {}",
                                handles.as_string(handle, id),
                                self.id_string(ids, handles, first),
                                self.id_string(ids, handles, index)
                            ),
                        )));
                    }
                }
            }
        }
        Ok(())
    }

    /// `CBioseq_Info::IdString()` of the Bioseq attached at `index`: its handles' `AsString()`.
    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:1221-1230
    fn id_string(&self, ids: &[Vec<Handle>], handles: &LiveHandles<'_>, index: usize) -> String {
        self.bioseq_ids(index)
            .iter()
            .zip(&ids[index])
            .map(|(id, handle)| handles.as_string(handle, id))
            .collect::<Vec<_>>()
            .join(" | ")
    }
}

const WALK_NULL: u8 = 1;
const WALK_AUTODEF: u8 = 2;

/// Whether makeblastdb's walks read an element stated as `NULL` at the Bioseq-set `set` itself:
/// the descriptors of a nuc-prot set (`CBioseq_set::eClass_nuc_prot`), which the check for
/// `Unverified` reads (`unverified_reads_null`), plus `WALK_AUTODEF` when any descriptor on the
/// set carries an `AutodefOptions` `User-object`.
fn set_walk_reads_null(set: V<'_>) -> u8 {
    let [class, descr] = set.pick([member::bioseq_set::CLASS, member::bioseq_set::DESCR]);
    if class.map(V::int) == Some(1) {
        unverified_reads_null(descr)
    } else if let Some(d) = descr {
        non_nuc_prot_set_has_autodef(d)
    } else {
        0
    }
}

// NCBI reference (598d8ae6): c++/src/objects/general/User_object.cpp:414-420
#[cold]
#[inline(never)]
fn non_nuc_prot_set_has_autodef(descr: V<'_>) -> u8 {
    for desc in descr.items() {
        if !desc.is_null() {
            if let ("user", user) = desc.choice() {
                let ty = user.field(member::user_object::TYPE);
                if !ty.is_null() {
                    if let ("str", name) = ty.choice() {
                        if name.str().eq_ignore_ascii_case(b"AutodefOptions") {
                            return WALK_AUTODEF;
                        }
                    }
                }
            }
        }
    }
    0
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:413-435
// NCBI reference (598d8ae6): c++/src/objects/general/User_object.cpp:414-420
#[cold]
#[inline(never)]
fn check_user_desc(user: V<'_>, descr: Option<V<'_>>, flags: &mut u8) -> Option<u8> {
    let ty = user.field(member::user_object::TYPE);
    if !ty.is_null() {
        if let ("str", name) = ty.choice() {
            let s = name.str();
            if s.eq_ignore_ascii_case(b"Unverified") {
                if *flags & WALK_AUTODEF == 0 {
                    if let Some(d) = descr {
                        *flags |= non_nuc_prot_set_has_autodef(d);
                    }
                }
                return Some(*flags);
            }
            if s.eq_ignore_ascii_case(b"AutodefOptions") {
                *flags |= WALK_AUTODEF;
            }
        }
    }
    None
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:413-435
/// Whether `IsUnverified` of the descriptors `descr` (of a Bioseq or a Bioseq-set) reads one
/// stated as `NULL`: it reads them in order up to the first `Unverified` user object, and notes
/// `WALK_AUTODEF` if any `AutodefOptions` user object is present.
fn unverified_reads_null(descr: Option<V<'_>>) -> u8 {
    let mut flags = 0u8;
    for desc in descr.into_iter().flat_map(V::items) {
        if desc.is_null() {
            return WALK_NULL;
        }
        if let ("user", user) = desc.choice() {
            if let Some(done) = check_user_desc(user, descr, &mut flags) {
                return done;
            }
        }
    }
    flags
}

// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:891-905
const BIOSEQ_ID_DUPLICATE: ThrowSite = ThrowSite {
    file: "src/objmgr/tse_info.cpp",
    line: 901,
    kind: "CObjMgrException::eAddDataError",
    function: Some("ncbi::objects::CTSE_Info::x_SetBioseqIds"),
};

// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:941-953
const SET_ID_DUPLICATE: ThrowSite = ThrowSite {
    file: "src/objmgr/tse_info.cpp",
    line: 951,
    kind: "CObjMgrException::eAddDataError",
    function: Some("ncbi::objects::CTSE_Info::x_SetBioseq_setId"),
};

// NCBI reference (598d8ae6): c++/src/objmgr/seq_annot_info.cpp:180-195, 222-280
// NCBI reference (598d8ae6): c++/src/objects/general/User_object.cpp (`GetFieldRef`, the first
// field whose label is the string asked for)
/// The elements that the attach of the annotation `annot` reads when it names it
/// (`CSeq_annot_Info::x_UpdateName`): its Annot-ids up to the first `other` one with an
/// accession, every Annotdesc, and of a `user` one whose type is the string "AnnotationTrack" (until
/// a zoom level was found) the fields up to the first labelled "ZoomLevel". The name changes no
/// output of LOSAT's; an element stated as `NULL` there is dereferenced (`RefElement::deref`).
fn annot_name(annot: V<'_>) -> Result<(), Stop> {
    for id in annot
        .get(member::seq_annot::ID)
        .into_iter()
        .flat_map(V::items)
    {
        if let ("other", text) = id.deref()?.choice() {
            if text.get(member::textannot_id::ACCESSION).is_some() {
                break;
            }
        }
    }
    let mut zoom_level = false;
    for desc in annot
        .get(member::seq_annot::DESC)
        .into_iter()
        .flat_map(V::items)
    {
        let ("user", user) = desc.deref()?.choice() else {
            continue;
        };
        if zoom_level
            || !matches!(user.field(member::user_object::TYPE).choice(), ("str", t) if t.str() == b"AnnotationTrack")
        {
            continue;
        }
        for field in user.field(member::user_object::DATA).items() {
            let field = field.deref()?;
            if matches!(field.field(member::user_field::LABEL).choice(), ("str", l) if l.str() == b"ZoomLevel")
            {
                if let ("int", level) = field.field(member::user_field::DATA).choice() {
                    zoom_level = level.int() >= 0;
                }
                break;
            }
        }
    }
    Ok(())
}
