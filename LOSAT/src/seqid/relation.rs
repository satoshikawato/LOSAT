//! How two Seq-ids relate, as NCBI's formatters and its scope ask it: the one owner of these
//! questions (line RG-KB item 12d; decisions KB-12c-3 and XT-X7-split-1 of
//! `remaining-gaps-20261112/DECISIONS.md`).
//!
//! - The scope's finding: [`scope_finds`], [`ScopeIndex`] and the keys they index
//!   ([`weak_keys`], [`kind_keys`], [`version_keys`], [`name_held_keys`], [`match_form`]; with
//!   `defline_set::scope_keys`, an id's own key): the Bioseq that NCBI's scope finds for an id, by
//!   the id itself or weakly.
//!
//! `CSeq_id::Match` of the Seq-ids of two reported sequences (an alignment row's and a mask's, line
//! RG-KB item 12d) and the questions of a reported subject against the queries of its scope
//! (whether the scope finds it as a query, by its own or a weak key, and by its display id) come
//! here too (lines XT X7-2, RG-KB X7-3). `seqid::id_scope` re-exports the scope's keys for its
//! callers.

use std::collections::HashMap;
use std::hash::{DefaultHasher, Hash, Hasher};

use super::defline_set::{scope_keys, upper_part, KEY_PART};
use super::model::ParsedSeqId;

/// For a text Seq-id with a name, the key of its name with its kind (with or without an accession)
/// and the key of the other kind, whatever the release: the two ids of two records that hold them
/// in turn have one name with and without an accession, which LOSAT's checks of two records of
/// one role refuse (`fasta_reader::believed`, `query_batch::QueryScope`; a query and a subject,
/// `id_scope`'s `add_record`, by [`weak_keys`]). NCBI's scope finds `gb|AAA00007.1|NAMEA` by `gb||NAMEA`, though `scope_keys`
/// tells them apart and `gb|AAA00008.1|NAMEA` is another sequence (probe of the review of
/// DECISIONS 15, 2026-11-02). The first is also the id's key of any release among its
/// [`name_held_keys`].
pub(crate) fn name_keys(id: &ParsedSeqId) -> Option<(u64, u64)> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let name = upper_part(text.name.as_ref()?, &mut buf);
    let accession = text.accession.is_some();
    Some((
        name_kind_key(&name, accession, NameRelease::Any),
        name_kind_key(&name, !accession, NameRelease::Any),
    ))
}

/// The release of a held name that a finding id asks for ([`name_kind_key`]).
#[derive(Clone, Copy, Hash)]
enum NameRelease<'a> {
    /// Any release, or none: what an id without a release finds.
    Any,
    /// This release, as written (NCBI compares it byte for byte).
    Is(&'a [u8]),
    /// None, in the Swiss-Prot tree: what the release "reviewed" or "unreviewed" also finds.
    SwissprotWithout,
    /// A name with no accession, version or release: what a `pir` or `prf` accession alone finds
    /// (`eOnlyName`).
    OnlyName,
}

/// The key of the name `name` (in upper case) of a text Seq-id with or without an accession, as
/// held with the release `release` ([`name_held_keys`]) or asked for by an id that finds it
/// ([`name_find_keys`]).
fn name_kind_key(name: &[u8], accession: bool, release: NameRelease<'_>) -> u64 {
    let mut hasher = DefaultHasher::new();
    (b"name kind", accession, name, release).hash(&mut hasher);
    hasher.finish()
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1355-1393 (`x_FindMatchByName`;
// the Swiss-Prot tree's `m_Type`, 1736-1739)
/// Adds to `keys` the keys by which an id finds the text Seq-id `id` by its name
/// ([`name_find_keys`]): its name and kind of accession with any release and with its own release
/// (none, in the Swiss-Prot tree), and, for a name alone (no accession, version or release), as a
/// name only.
pub(crate) fn name_held_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    let Some(text) = id.textseq() else {
        return;
    };
    let Some(name) = &text.name else {
        return;
    };
    let mut buf = [0; KEY_PART];
    let name = upper_part(name, &mut buf);
    let accession = text.accession.is_some();
    keys.push(name_kind_key(&name, accession, NameRelease::Any));
    match (&text.release, id) {
        (Some(release), _) => keys.push(name_kind_key(
            &name,
            accession,
            NameRelease::Is(release.as_slice()),
        )),
        (None, ParsedSeqId::Swissprot(_)) => keys.push(name_kind_key(
            &name,
            accession,
            NameRelease::SwissprotWithout,
        )),
        (None, _) => {}
    }
    if !accession && text.version.is_none() && text.release.is_none() {
        keys.push(name_kind_key(&name, false, NameRelease::OnlyName));
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1244-1248 and 1355-1393
/// Adds to `keys` the keys ([`name_held_keys`]) of the text Seq-ids that `id` finds by its name
/// (`x_FindMatchByName` with `id`): not where both have an accession; without a release, any
/// release; with a release, that release, and, for "reviewed" or "unreviewed", none in the
/// Swiss-Prot tree. So `sp|P01001.1|NAMEA` (FASTA's `sp|` sets "reviewed") finds `sp||NAMEA`,
/// neither `tr||NAMEA` ("unreviewed") nor `gb||NAMEA`, which `gb|AAA00001.1|NAMEA` finds (probe of
/// line RG-X item X7-1w, relations R3name, R3rel, R3gb and R3x).
fn name_find_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    let Some(text) = id.textseq() else {
        return;
    };
    let Some(name) = &text.name else {
        return;
    };
    let mut buf = [0; KEY_PART];
    let name = upper_part(name, &mut buf);
    let kinds: &[bool] = if text.accession.is_some() {
        &[false]
    } else {
        &[false, true]
    };
    for &accession in kinds {
        match text.release.as_deref() {
            None => keys.push(name_kind_key(&name, accession, NameRelease::Any)),
            Some(release) => {
                keys.push(name_kind_key(&name, accession, NameRelease::Is(release)));
                if matches!(release, b"reviewed" | b"unreviewed") {
                    keys.push(name_kind_key(
                        &name,
                        accession,
                        NameRelease::SwissprotWithout,
                    ));
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1494-1507
// `x_FindMatchByAcc` takes every version of an accession without one (and the packed path at
// 1469-1479 alike), `x_FindMatchByName` the names by their accessions and releases
// (`name_find_keys`).
/// Adds to `keys` the keys (`version_keys`, [`name_held_keys`]) of the text Seq-ids that NCBI's
/// scope finds by `id` where no sequence it holds has `id` itself (`GetMatchingHandles` with
/// `eAllowWeakMatch`): for an accession without a version, that accession with one; for a name,
/// that name as [`name_find_keys`] takes it (with an accession, a name alone; alone, any other id
/// of that name; with NCBI's rule of releases); for a `pir` or `prf` accession alone, that text as
/// a name only; in any letter case and across the alternatives (`CSeq_id_Mapper::
/// GetMatchingHandles` asks every text tree). A sequence that holds one of them has it among its
/// `kind_keys`. NCBI 2.17.0 shows a query read with `-parse_deflines` that has one for a reported
/// database sequence, and, where it reads the reported sequences one by one
/// (`PRE_FETCH_SEQS_LIMIT`), another reported sequence read before (probe of line DBID N2c,
/// `blastdb-ids-20261021/R/weak/p1.out`). Not the other way: `gb|X|` for `gb|X.1|`, `pir|ABCD|`
/// for `pir||ABCD`.
pub(crate) fn weak_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    let Some(text) = id.textseq() else {
        return;
    };
    if text.version.is_none() {
        keys.extend(version_keys(id).map(|(_, versioned)| versioned));
    }
    name_find_keys(id, keys);
    if let (ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_), Some(accession), None, None, None) =
        (id, &text.accession, text.version, &text.name, &text.release)
    {
        keys.push(name_kind_key(
            &upper_part(accession, &mut [0; KEY_PART]),
            false,
            NameRelease::OnlyName,
        ));
    }
}

/// Adds to `keys` the keys of `id` that `weak_keys` gives for the ids that find it.
pub(crate) fn kind_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    keys.extend(version_keys(id).map(|(own, _)| own));
    name_held_keys(id, keys);
}

/// For a text Seq-id with an accession, the key of its accession with its kind of version (with or
/// without one) and the key of the other kind. NCBI's BLASTN writes `CScope::GetSynonyms: ... is
/// resolved to another Bioseq` for the pair (probe `db.pd.blastn.ver`, 2026-10-31).
pub(crate) fn version_keys(id: &ParsedSeqId) -> Option<(u64, u64)> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let accession = upper_part(text.accession.as_ref()?, &mut buf);
    let versioned = text.version.is_some();
    Some((
        version_kind_key(&accession, versioned),
        version_kind_key(&accession, !versioned),
    ))
}

/// One key of `version_keys` of a text Seq-id with an accession: of its own kind of version
/// (`own`), or of the other kind.
pub(crate) fn version_key(id: &ParsedSeqId, own: bool) -> Option<u64> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let accession = upper_part(text.accession.as_ref()?, &mut buf);
    Some(version_kind_key(&accession, text.version.is_some() == own))
}

/// The key of the accession `accession` (in upper case) of a text Seq-id with or without a version
/// (`version_keys`).
fn version_kind_key(accession: &[u8], versioned: bool) -> u64 {
    let mut hasher = DefaultHasher::new();
    (b"version kind", versioned, accession).hash(&mut hasher);
    hasher.finish()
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

    /// The Bioseqs that NCBI's scope finds for `id` in this data source, in order: those with an
    /// id that the scope takes for `id` itself (`x_FindBestTSE`), else those with an id that `id`
    /// matches weakly (`GetMatchingHandles` with `eAllowWeakMatch`: an accession without a version
    /// finds every version of it, one with a version only that version, `x_FindMatchByAcc`).
    /// Of several, NCBI takes the better weak match (`IsBetter`) or throws its conflict of TSEs;
    /// the callers refuse them.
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
