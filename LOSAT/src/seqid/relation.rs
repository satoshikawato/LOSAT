//! How two Seq-ids relate, as NCBI's formatters and its scope ask it: the one owner of these
//! questions (line RG-KB item 12d; decisions KB-12c-3 and XT-X7-split-1 of
//! `remaining-gaps-20261112/DECISIONS.md`).
//!
//! - [`matches()`]: `CSeq_id::Match`, `defline_set::compare` (the port of `CSeq_id::Compare`) giving
//!   `Sic::Yes`: a text Seq-id's accession, else its name, in any letter case, the versions
//!   compared only where both ids have one, across the GenBank-like alternatives; every other
//!   alternative by its own `Match`.
//! - [`row_matches`] and [`RowPairs`]: `matches` of the Seq-ids of two reported sequences
//!   (`report::seqid::SeqId`: a generated local id, a database's ordinal id, a parsed id), what
//!   `CDisplaySeqalign::x_FillLocList` asks of a mask's id and an alignment row's: a mask goes to
//!   the first row whose id matches its own and whose range meets it
//!   (`report::query_anchored::fill_row_loc_list`, `fill_loc_list`).
//! - The scope's finding: [`scope_finds`], [`ScopeIndex`] and the keys they index
//!   ([`weak_keys`], [`kind_keys`], [`version_keys`], [`name_keys`], [`match_form`]; with
//!   `defline_set::scope_keys`, an id's own key): the Bioseq that NCBI's scope finds for an id, by
//!   the id itself or weakly.
//!
//! The questions of a reported subject against the queries of its scope (whether the scope finds
//! it as a query, by its own or a weak key, and by its display id) come here too (lines XT X7-2,
//! RG-KB X7-3). `seqid::id_scope` re-exports the scope's keys for its callers.

use std::collections::{HashMap, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};

use super::defline_set::{
    compare, general_id_match, local_str_match, object_str_match, scope_keys, upper_part, Sic,
    KEY_PART,
};
use super::model::ParsedSeqId;
use crate::report::seqid::SeqId;

// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:1065-1070
/// `CSeq_id::Match`: whether `CSeq_id::Compare` (`defline_set::compare`) finds `a` and `b` the
/// same.
pub(crate) fn matches(a: &ParsedSeqId, b: &ParsedSeqId) -> bool {
    compare(a, b) == Sic::Yes
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4305-4306
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:364-367
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:2221-2238
/// Whether the Seq-ids `a` and `b` of two reported sequences match (`CSeq_id::Match`, [`matches()`]):
/// a generated id (`Query_N`, `Subject_N`) as the local id of that string, a sequence of a
/// database without parsed Seq-ids as the `general` id of the database `BL_ORD_ID` and its OID.
/// The generated ids are compared as those Seq-ids without building them
/// (`defline_set::local_str_match`, `general_id_match`, `object_str_match`: `compare`'s own
/// matchers).
pub(crate) fn row_matches(a: SeqId<'_>, b: SeqId<'_>) -> bool {
    match (a, b) {
        (SeqId::Db(a), SeqId::Db(b)) => matches(a, b),
        // Two `general` ids of one database: their tags, two numbers (`CDbtag::Match`).
        (SeqId::BlOrdId(a), SeqId::BlOrdId(b)) => a == b,
        // A `local` and a `general` id: `Compare` gives `e_DIFF`.
        (SeqId::Local(_), SeqId::BlOrdId(_)) | (SeqId::BlOrdId(_), SeqId::Local(_)) => false,
        (SeqId::Local(a), SeqId::Local(b)) => object_str_match(a.as_bytes(), b.as_bytes()),
        (SeqId::Local(text), SeqId::Db(id)) | (SeqId::Db(id), SeqId::Local(text)) => {
            local_str_match(text.as_bytes(), id)
        }
        (SeqId::BlOrdId(oid), SeqId::Db(id)) | (SeqId::Db(id), SeqId::BlOrdId(oid)) => {
            // An OID is below 2^31 (an `Int4` in NCBI, `report::seqid::SeqId::write`).
            general_id_match(BL_ORD_ID, oid.get() as i32, id)
        }
    }
}

/// The database of the `general` id of a database sequence without parsed Seq-ids
/// (`gnl|BL_ORD_ID|n`, `row_matches`).
const BL_ORD_ID: &[u8] = b"BL_ORD_ID";

// No NCBI counterpart: the pairs whose rows match, found once for a report, so that the rows of
// each HSP ask a set (empty in nearly every search) and not the ids.
/// The pairs (query, subject) of a report whose Seq-ids match ([`row_matches`]): the pairs of
/// whose HSPs `x_FillLocList` may place a query's mask on the subject's row, and a subject's on the
/// query's.
#[derive(Clone, Debug, Default)]
pub(crate) struct RowPairs {
    pairs: HashSet<(u32, u32)>,
}

impl RowPairs {
    /// The pairs of `pairs` (query and subject index, an HSP's; a pair may come again) whose ids
    /// `query_id` and `subject_id` match.
    pub(crate) fn of<'i>(
        pairs: impl IntoIterator<Item = (u32, u32)>,
        query_id: impl Fn(u32) -> SeqId<'i>,
        subject_id: impl Fn(u32) -> SeqId<'i>,
    ) -> Self {
        let mut found = HashSet::new();
        // The HSPs of a pair come together: each pair is asked once per run of them.
        let mut last = None;
        for pair in pairs {
            if last == Some(pair) {
                continue;
            }
            last = Some(pair);
            if row_matches(query_id(pair.0), subject_id(pair.1)) {
                found.insert(pair);
            }
        }
        Self { pairs: found }
    }

    /// Whether the rows of query `q_idx` and subject `s_idx` match.
    #[inline(always)]
    pub(crate) fn matches(&self, q_idx: u32, s_idx: u32) -> bool {
        !self.pairs.is_empty() && self.pairs.contains(&(q_idx, s_idx))
    }
}

/// For a text Seq-id with a name, the key of its name with its kind (with or without an accession)
/// and the key of the other kind. NCBI's scope finds `gb|AAA00007.1|NAMEA` by `gb||NAMEA`, though
/// `scope_keys` tells them apart and `gb|AAA00008.1|NAMEA` is another sequence (probe of the review
/// of DECISIONS 15, 2026-11-02).
pub(crate) fn name_keys(id: &ParsedSeqId) -> Option<(u64, u64)> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let name = upper_part(text.name.as_ref()?, &mut buf);
    Some(part_keys(NAME_KIND, &name, text.accession.is_some()))
}

/// The label of the keys of `name_keys`.
const NAME_KIND: &[u8] = b"name kind";

/// The label of the keys of `version_keys`.
const VERSION_KIND: &[u8] = b"version kind";

/// The keys of the part `part` (in upper case) of a text Seq-id under the label `label`
/// (`NAME_KIND`, `VERSION_KIND`): of its kind `kind`, and of the other kind. The label and the
/// part are hashed once for both.
fn part_keys(label: &[u8], part: &[u8], kind: bool) -> (u64, u64) {
    let mut own = DefaultHasher::new();
    (label, part).hash(&mut own);
    let mut other = own.clone();
    kind.hash(&mut own);
    (!kind).hash(&mut other);
    (own.finish(), other.finish())
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1494-1507
// `x_FindMatchByAcc` takes every version of an accession without one (and the packed path at
// 1469-1479 alike), `x_FindMatchByName` with an accession only the name-only ids (1367-1372),
// and without one any id of that name; for a `pir` or `prf` accession alone (1480-1487 packed),
// the ids of that name with no accession, version or release (`eOnlyName`, 1385-1390).
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2786-2792 (`sp|` and `tr|` set a release)
/// Adds to `keys` the keys (`version_keys`, `name_keys`) of the text Seq-ids that NCBI's scope
/// finds by `id` where no sequence it holds has `id` itself (`GetMatchingHandles` with
/// `eAllowWeakMatch`): for an accession without a version, that accession with one; for a name
/// with an accession, the name alone; for a name alone, the name with an accession (the
/// `name_keys` leave out the release that NCBI also compares for a name, so they are a superset);
/// for a `pir` or `prf` accession alone, that text as the name of an id with nothing else, as
/// NCBI's `eOnlyName` finds it (not `sp||X`, whose release NCBI's reader sets; line RG-XT probe
/// x72l). NCBI skips that lookup for an accession that packs when its tree holds an unpacked
/// accession of the same prefix; the key still finds the name there, so LOSAT refuses where NCBI
/// writes, never the other way. In any letter case and across the alternatives
/// (`CSeq_id_Mapper::GetMatchingHandles` asks every text tree). A sequence that holds one of them
/// has it among its `kind_keys`. NCBI 2.17.0 shows a query read with `-parse_deflines` that has
/// one for a reported database sequence, and, where it reads the reported sequences one by one
/// (`PRE_FETCH_SEQS_LIMIT`), another reported sequence read before (probe of line DBID N2c,
/// `blastdb-ids-20261021/R/weak/p1.out`). Not the other way: `gb|X|` for `gb|X.1|`, `pir|ABCD|`
/// for `pir||ABCD`.
pub(crate) fn weak_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    SeqIdKeys::for_weak(id).weak(keys);
}

/// Adds to `keys` the keys of `id` that `weak_keys` gives for the ids that find it.
pub(crate) fn kind_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    SeqIdKeys::of(id).kinds(keys);
}

/// The keys of the Seq-id `id` by which the scope relates it to the ids of other sequences, each
/// built once: its `version_keys` and `name_keys`, and from them its `kind_keys` and `weak_keys`
/// (`id_scope::IdScope::add_record` asks `kinds` and `finds_only_name` of each id it reads, and
/// `kind_keys` and `weak_keys` ask one each).
#[derive(Clone, Copy, Debug)]
pub(crate) struct SeqIdKeys<'i> {
    id: &'i ParsedSeqId,
    /// `version_keys(id)`.
    pub(crate) versions: Option<(u64, u64)>,
    /// `name_keys(id)`.
    pub(crate) names: Option<(u64, u64)>,
}

impl<'i> SeqIdKeys<'i> {
    /// The keys of `id` for `weak` alone (`weak_keys`): `versions` is left out (`None`) where
    /// `weak` does not read it, for an id that has a version or is not a text Seq-id.
    fn for_weak(id: &'i ParsedSeqId) -> Self {
        let versions = id
            .textseq()
            .is_some_and(|text| text.version.is_none())
            .then(|| version_keys(id))
            .flatten();
        Self {
            id,
            versions,
            names: name_keys(id),
        }
    }

    /// The keys of `id`.
    pub(crate) fn of(id: &'i ParsedSeqId) -> Self {
        Self {
            id,
            versions: version_keys(id),
            names: name_keys(id),
        }
    }

    /// Adds to `keys` the `kind_keys` of the id: the own kinds of `versions` and `names`, and
    /// `only_name`, which it returns.
    pub(crate) fn kinds(&self, keys: &mut Vec<u64>) -> Option<u64> {
        keys.extend(self.versions.map(|(own, _)| own));
        keys.extend(self.names.map(|(own, _)| own));
        let only_name = self.only_name();
        keys.extend(only_name);
        only_name
    }

    /// Adds to `keys` the `weak_keys` of the id: the other kind of `versions` for an accession
    /// without a version, the other kind of `names`, and `finds_only_name`.
    pub(crate) fn weak(&self, keys: &mut Vec<u64>) {
        if self.id.textseq().is_some_and(|text| text.version.is_none()) {
            keys.extend(self.versions.map(|(_, versioned)| versioned));
        }
        keys.extend(self.names.map(|(_, other)| other));
        keys.extend(self.finds_only_name());
    }

    /// For a text Seq-id with a name and nothing else, the key of `kind_keys` by which a `pir` or
    /// `prf` accession alone finds it (`finds_only_name`).
    pub(crate) fn only_name(&self) -> Option<u64> {
        let text = self.id.textseq()?;
        let (Some(name), None, None, None) =
            (&text.name, &text.accession, text.version, &text.release)
        else {
            return None;
        };
        Some(only_name_key(&upper_part(name, &mut [0; KEY_PART])))
    }

    /// For a `pir` or `prf` Seq-id with an accession alone, the key of `weak_keys` by which it finds
    /// that text as the name of an id with nothing else (`only_name`).
    pub(crate) fn finds_only_name(&self) -> Option<u64> {
        let text = self.id.textseq()?;
        let (ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_), Some(accession), None, None, None) = (
            self.id,
            &text.accession,
            text.version,
            &text.name,
            &text.release,
        ) else {
            return None;
        };
        Some(only_name_key(&upper_part(accession, &mut [0; KEY_PART])))
    }
}

/// The key of the name `name` (in upper case) of a text Seq-id that has nothing else, which a `pir`
/// or `prf` accession alone finds (`weak_keys`).
fn only_name_key(name: &[u8]) -> u64 {
    let mut hasher = DefaultHasher::new();
    (b"only name", name).hash(&mut hasher);
    hasher.finish()
}

/// For a text Seq-id with an accession, the key of its accession with its kind of version (with or
/// without one) and the key of the other kind. NCBI's BLASTN writes `CScope::GetSynonyms: ... is
/// resolved to another Bioseq` for the pair (probe `db.pd.blastn.ver`, 2026-10-31).
pub(crate) fn version_keys(id: &ParsedSeqId) -> Option<(u64, u64)> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let accession = upper_part(text.accession.as_ref()?, &mut buf);
    Some(part_keys(VERSION_KIND, &accession, text.version.is_some()))
}

/// One key of `version_keys` of a text Seq-id with an accession: of its own kind of version
/// (`own`), or of the other kind.
pub(crate) fn version_key(id: &ParsedSeqId, own: bool) -> Option<u64> {
    version_keys(id).map(|(own_kind, other_kind)| if own { own_kind } else { other_kind })
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:141-156
// NCBI reference (598d8ae6): c++/src/objects/seqloc/PDB_seq_id.cpp:53-67
/// The bit of the form of a Seq-id among the Seq-ids that `CSeq_id::Match` takes for one though
/// `defline_set::scope_keys` tells them apart (0 for any other Seq-id): for a text Seq-id with an
/// accession, its accession with or without a version (`MATCH_FORMS_ACCESSION`); for a PDB Seq-id,
/// its molecule with or without a `chain` and a `chain_id` (`MATCH_FORMS_PDB`). Two Seq-ids that
/// `defline_set::compare` finds the same (`Sic::Yes`) with different `scope_keys` share the
/// accession (`version_keys`) or the molecule and differ in the form: ids of one form match only
/// where they are equal there (one accession with one version, one molecule with the same chains).
pub(crate) fn match_form(id: &ParsedSeqId) -> u8 {
    match id {
        ParsedSeqId::Pdb(pdb) => {
            1 << (2 + u8::from(pdb.chain.is_some()) + 2 * u8::from(pdb.chain_id.is_some()))
        }
        _ => id
            .textseq()
            .filter(|text| text.accession.is_some())
            .map_or(0, |text| 1 << u8::from(text.version.is_some())),
    }
}

/// The forms of `match_form` of a text Seq-id's accession.
pub(crate) const MATCH_FORMS_ACCESSION: u8 = 0b11;

/// The forms of `match_form` of a PDB Seq-id.
pub(crate) const MATCH_FORMS_PDB: u8 = 0b11_1100;

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1253-1290
/// The Bioseqs of one data source of NCBI's scope (an archive's queries, its `-subject` Bioseqs)
/// by the keys of their ids, for the lookups of `CDataSource_ScopeInfo::x_GetSeqMatch`
/// ([`ScopeIndex::finds`]): `defline_set::scope_keys` of each id (the Bioseqs that hold the id
/// itself: a text Seq-id's accession with its version, so `gb|X.1|` is not `gb|X|`) and
/// `kind_keys` of each id (the Bioseqs that an id matches weakly, `weak_keys`).
#[derive(Debug, Default)]
pub(crate) struct ScopeIndex {
    own: HashMap<u64, Vec<usize>>,
    weak: HashMap<u64, Vec<usize>>,
}

impl ScopeIndex {
    /// Adds the Bioseq `item` (not below a Bioseq added before) with the id `id`.
    pub(crate) fn add(&mut self, item: usize, id: &ParsedSeqId) {
        let mut keys = Vec::new();
        scope_keys(id, &mut keys);
        Self::insert(&mut self.own, &keys, item);
        keys.clear();
        kind_keys(id, &mut keys);
        Self::insert(&mut self.weak, &keys, item);
    }

    fn insert(map: &mut HashMap<u64, Vec<usize>>, keys: &[u64], item: usize) {
        for &key in keys {
            let items = map.entry(key).or_default();
            if items.last() != Some(&item) {
                items.push(item);
            }
        }
    }

    /// The Bioseqs that hold `id` itself (`scope_keys`), in order.
    pub(crate) fn holds(&self, id: &ParsedSeqId) -> Vec<usize> {
        let mut keys = Vec::new();
        scope_keys(id, &mut keys);
        Self::found(&self.own, &keys)
    }

    /// The Bioseqs that NCBI's scope finds for `id` in this data source, in order: those with an
    /// id that the scope takes for `id` itself (`x_FindBestTSE`), else those with an id that `id`
    /// matches weakly (`GetMatchingHandles` with `eAllowWeakMatch`: an accession without a version
    /// finds every version of it, one with a version only that version, `x_FindMatchByAcc`).
    /// Of several, NCBI takes the better weak match (`IsBetter`, else the later handle) or throws
    /// its conflict of TSEs: `blast_formatter`'s loaded database sequences take NCBI's choice
    /// (`QueryLookups::loaded_sequence`); its query Bioseqs and query locations of the request
    /// (`ScopeBioseqs::row_query`) refuse several.
    pub(crate) fn finds(&self, id: &ParsedSeqId) -> Vec<usize> {
        let mut keys = Vec::new();
        scope_keys(id, &mut keys);
        let found = Self::found(&self.own, &keys);
        if !found.is_empty() {
            return found;
        }
        keys.clear();
        weak_keys(id, &mut keys);
        Self::found(&self.weak, &keys)
    }

    fn found(map: &HashMap<u64, Vec<usize>>, keys: &[u64]) -> Vec<usize> {
        let mut found: Vec<usize> = keys
            .iter()
            .filter_map(|key| map.get(key))
            .flatten()
            .copied()
            .collect();
        found.sort_unstable();
        found.dedup();
        found
    }
}

/// Whether NCBI's scope finds a Bioseq that has the id `held` for the id `id` (the lookup of
/// [`ScopeIndex::finds`] in a data source of that one Bioseq).
pub(crate) fn scope_finds(held: &ParsedSeqId, id: &ParsedSeqId) -> bool {
    let (mut held_keys, mut id_keys) = (Vec::new(), Vec::new());
    scope_keys(held, &mut held_keys);
    scope_keys(id, &mut id_keys);
    if held_keys.iter().any(|key| id_keys.contains(key)) {
        return true;
    }
    held_keys.clear();
    id_keys.clear();
    kind_keys(held, &mut held_keys);
    weak_keys(id, &mut id_keys);
    held_keys.iter().any(|key| id_keys.contains(key))
}

#[cfg(test)]
#[path = "relation_tests.rs"]
mod tests;
