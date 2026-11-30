//! The record of a GenBank / EMBL / DDBJ family that NCBI's object manager keeps while a handle
//! holds it, and the type a search program prints for the ids of the family.
//!
//! GenBank, EMBL and DDBJ Seq-ids with a packing accession share one `CSeq_id_Textseq_Info` per
//! accession prefix (without case), number of digits and version, made with the type of the id
//! that first made a handle of it (`CSeq_id_Handle::GetHandle`, seq_id_tree.cpp:1161-1185); every
//! handle of the family then gives back that type (`CSeq_id_Handle::GetSeqId`, [`handle_seq_id`]).
//! `qseqid` and `sseqid` of a search program print the handles' Seq-ids, so `emb|AB000014.1|`
//! prints as `gb|AB000014.1|` where a `gb|AB000011.1|` made a handle first (item 6g, probes of
//! 6G-1: F3/tmp/6g). The record lives as long as one handle of it lives: the scope's (a query's
//! Bioseq, a `-subject` Bioseq, a loaded sequence's ids), which `ResetScopeHistory` drops at the
//! end of each query batch against a database and never drops under `-subject`
//! (`CBlastFormat::m_IsBl2Seq`), and the BLAST database loader's `m_Ids` (1,000 handles).
//!
//! [`FamilyRun`] is the one owner of the record: its callers fill it in NCBI's order of handle
//! creation ([`FamilyRun::make_handle`]), drop what a scope reset drops ([`FamilyRun::reset`],
//! [`FamilyRun::keep`]) and read it where a handle's id is printed ([`FamilyRun::handle_id`]).
//! A run that never met two of the three types ([`Kinds`]) has no work: the callers skip the
//! record, and the printing is the id's own.
//!
//! NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:825-880, 1161-1185
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314

use std::borrow::Cow;

use rustc_hash::FxHashMap;

use super::mask_handle::{handle_seq_id, mask_info_key};
use super::model::ParsedSeqId;

/// Which of GenBank, EMBL and DDBJ a set of ids holds: a bit each. The run needs the record only
/// where two bits are set ([`Kinds::mixed`]); every other run prints each id's own type.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct Kinds(u8);

impl Kinds {
    /// The kind of `id`: none for an id of another alternative.
    #[inline]
    pub(crate) fn of(id: &ParsedSeqId) -> Self {
        match id {
            ParsedSeqId::Genbank(_) => Kinds(1),
            ParsedSeqId::Embl(_) => Kinds(2),
            ParsedSeqId::Ddbj(_) => Kinds(4),
            _ => Kinds(0),
        }
    }

    /// The kinds of both.
    #[inline]
    pub(crate) fn with(self, other: Kinds) -> Self {
        Kinds(self.0 | other.0)
    }

    /// Whether two of the three kinds are present.
    #[inline]
    pub(crate) fn mixed(self) -> bool {
        self.0.count_ones() >= 2
    }

    /// The kinds of `ids`.
    pub(crate) fn of_all<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> Self {
        ids.into_iter()
            .fold(Kinds::default(), |kinds, id| kinds.with(Kinds::of(id)))
    }
}

/// The families that handles hold now, each with the Seq-id that made its record.
#[derive(Clone, Debug, Default)]
pub(crate) struct FamilyRun {
    /// By `mask_info_key`: the Seq-id that first made a handle of the family.
    first: FxHashMap<Vec<u8>, ParsedSeqId>,
    /// Whether a family has met an id of another of the three types than its first.
    retyped: bool,
}

impl FamilyRun {
    /// `CSeq_id_Handle::GetHandle(id)`: the family of `id` gets its record with `id` where it has
    /// none. An id of another alternative than GenBank, EMBL and DDBJ makes none (its info is its
    /// own).
    pub(crate) fn make_handle(&mut self, id: &ParsedSeqId) {
        if Kinds::of(id) == Kinds::default() {
            return;
        }
        let Ok(Some(key)) = mask_info_key(id) else {
            return;
        };
        match self.first.get(&key) {
            Some(first) => {
                if first.alternative() != id.alternative() {
                    self.retyped = true;
                }
            }
            None => {
                self.first.insert(key, id.clone());
            }
        }
    }

    /// `make_handle` of each id, in order.
    pub(crate) fn make_handles<'a>(&mut self, ids: impl IntoIterator<Item = &'a ParsedSeqId>) {
        for id in ids {
            self.make_handle(id);
        }
    }

    /// Whether some handle of the record has met an id of another type than its family's: only
    /// then does a printed id differ from its own ([`FamilyRun::handle_id`]).
    #[inline]
    pub(crate) fn retypes(&self) -> bool {
        self.retyped
    }

    /// The Seq-id of the handle that `GetHandle(id)` gives (`GetSeqId`): `id` where it is not of
    /// GenBank, EMBL or DDBJ, or its family has no record, or the record's type is its own; else
    /// `id` of the type of the record. The family of an id that no handle has met keeps its own.
    pub(crate) fn handle_id<'a>(&self, id: &'a ParsedSeqId) -> Cow<'a, ParsedSeqId> {
        if !self.retyped || Kinds::of(id) == Kinds::default() {
            return Cow::Borrowed(id);
        }
        let Ok(Some(key)) = mask_info_key(id) else {
            return Cow::Borrowed(id);
        };
        match self.first.get(&key) {
            Some(first) if first.alternative() != id.alternative() => {
                Cow::Owned(handle_seq_id(first, id))
            }
            _ => Cow::Borrowed(id),
        }
    }

    /// `ResetDataAndHistory`: no handle holds a family any more.
    pub(crate) fn reset(&mut self) {
        self.first.clear();
        self.retyped = false;
    }

    /// The scope's reset where handles of the loader's `m_Ids` still hold some families: the
    /// records whose family `held` says (by its `mask_info_key`) stay, the others are gone.
    pub(crate) fn keep(&mut self, held: impl Fn(&[u8]) -> bool) {
        self.first.retain(|key, _| held(key));
    }

    /// The families of the record by `mask_info_key`, for a caller that asks the loader what it
    /// holds ([`FamilyRun::keep`]).
    pub(crate) fn families(&self) -> impl Iterator<Item = &[u8]> {
        self.first.keys().map(Vec::as_slice)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seqid::model::TextseqId;

    fn id(kind: u8, acc: &str, version: i32) -> ParsedSeqId {
        let text = TextseqId {
            accession: Some(acc.as_bytes().to_vec()),
            version: Some(version),
            name: None,
            release: None,
        };
        match kind {
            b'g' => ParsedSeqId::Genbank(text),
            b'e' => ParsedSeqId::Embl(text),
            _ => ParsedSeqId::Ddbj(text),
        }
    }

    fn shown(family: &FamilyRun, id: &ParsedSeqId) -> String {
        let mut out = Vec::new();
        crate::seqid::label::fasta(&family.handle_id(id), &mut out);
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn the_first_handle_of_a_family_gives_its_type() {
        let mut family = FamilyRun::default();
        family.make_handle(&id(b'g', "AB000011", 1));
        family.make_handle(&id(b'e', "AB000014", 1));
        assert!(family.retypes());
        assert_eq!(shown(&family, &id(b'e', "AB000014", 1)), "gb|AB000014.1|");
        assert_eq!(shown(&family, &id(b'd', "AB000015", 1)), "gb|AB000015.1|");
        assert_eq!(shown(&family, &id(b'g', "AB000011", 1)), "gb|AB000011.1|");
    }

    #[test]
    fn a_family_is_prefix_digits_and_version() {
        let mut family = FamilyRun::default();
        family.make_handle(&id(b'g', "AB000011", 1));
        // another version, digit count and prefix are other records
        for other in [id(b'e', "AB000011", 2), id(b'e', "AB0000111", 1), id(b'e', "AC000011", 1)] {
            family.make_handle(&other);
            assert!(!family.retypes());
            assert_eq!(&*family.handle_id(&other), &other);
        }
        family.make_handle(&id(b'e', "ab000099", 1));
        assert!(family.retypes());
    }

    #[test]
    fn an_unmixed_run_prints_its_own_ids() {
        let mut family = FamilyRun::default();
        family.make_handles([&id(b'e', "AB000011", 1), &id(b'e', "AB000012", 1)]);
        assert!(!family.retypes());
        let own = id(b'e', "AB000012", 1);
        assert!(matches!(family.handle_id(&own), Cow::Borrowed(_)));
    }

    #[test]
    fn a_reset_drops_the_record_and_keep_holds_the_named_families() {
        let mut family = FamilyRun::default();
        family.make_handles([&id(b'g', "AB000011", 1), &id(b'e', "AB000014", 1)]);
        let held: Vec<Vec<u8>> = family.families().map(<[u8]>::to_vec).collect();
        let mut kept = family.clone();
        kept.keep(|key| held.iter().any(|k| k == key));
        assert_eq!(kept.families().count(), 1);
        kept.make_handle(&id(b'e', "AB000015", 1));
        assert_eq!(shown(&kept, &id(b'e', "AB000015", 1)), "gb|AB000015.1|");
        family.reset();
        family.make_handle(&id(b'e', "AB000015", 1));
        family.make_handle(&id(b'g', "AB000016", 1));
        assert_eq!(shown(&family, &id(b'g', "AB000016", 1)), "emb|AB000016.1|");
    }

    #[test]
    fn kinds_tell_a_mixed_set() {
        let one = Kinds::of_all([&id(b'g', "AB000011", 1), &id(b'g', "AB000012", 1)]);
        assert!(!one.mixed());
        let two = one.with(Kinds::of(&id(b'd', "AB000013", 1)));
        assert!(two.mixed());
    }
}
