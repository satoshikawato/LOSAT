//! The Seq-ids of the queries and subjects of one search under `-parse_deflines`, which NCBI keeps
//! in one scope: it finds a sequence again by its id, so a query and a subject with one id show as
//! one sequence (`dropin-survey-20261029/DI7/DECISIONS.md` 8, 12). A database sequence with the id
//! of a query, which shows as that query, is the query batches' (`query_batch::QueryScopes`):
//! against a database NCBI empties the scope after each batch.
//!
//! A record given as both query and subject (its defline and letters: `RecordMark`) is one
//! sequence to the scope too, and the reports are those of two records, except where outfmt 0
//! draws its masks (`DECISIONS.md` 15, 19). A record of a nucleotide and of a protein reader never
//! is one record: NCBI stops with an exception when it reports such a hit (`eBadAlignment`).

use std::collections::{HashMap, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};
use std::sync::Mutex;

use super::defline_set::{scope_keys, upper_part, KEY_PART};
use super::label;
use super::model::ParsedSeqId;

/// What tells a record from another of the same ids, taken while it is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RecordMark {
    /// Of its molecule, its defline as written (the archive shows the query's for both: `>a` and
    /// `>lcl|a` are one id, not one record) and its letters in upper case (`U` as `T` in a
    /// nucleotide record: NCBI's packed letters do not tell them apart).
    digest: u64,
    /// Whether it has lower-case letters.
    lowercase: bool,
}

impl RecordMark {
    /// The mark of the record with the defline `defline`, whose letters are `letters` in upper case
    /// and `gaps` (position, length) between them.
    pub fn new(
        defline: &[u8],
        protein: bool,
        letters: &[u8],
        gaps: impl Iterator<Item = (u32, u32)>,
        lowercase: bool,
    ) -> Self {
        let mut hasher = DefaultHasher::new();
        protein.hash(&mut hasher);
        defline.hash(&mut hasher);
        for gap in gaps {
            gap.hash(&mut hasher);
        }
        // `write` takes the bytes as one stream, in any pieces.
        let mut piece = [0u8; 4096];
        for part in letters.chunks(piece.len()) {
            for (out, &letter) in piece.iter_mut().zip(part) {
                *out = if letter == b'U' && !protein {
                    b'T'
                } else {
                    letter
                };
            }
            hasher.write(&piece[..part.len()]);
        }
        Self {
            digest: hasher.finish(),
            lowercase,
        }
    }
}

/// A record that a reader of the other role has read too.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SharedRecord {
    /// Whether one of the two copies has lower-case letters.
    pub lowercase: bool,
}

/// The ids of the records that the readers of one search have read (`IdScope::add_record`).
#[derive(Debug, Default)]
pub struct IdScope {
    records: Mutex<Records>,
}

/// What `IdScope` holds.
#[derive(Clone, Debug, Default)]
struct Records {
    /// By `scope_keys` and `kind_keys` (the own keys of `version_keys` and `name_keys` among
    /// them): the queries, the subjects. A record without a mark is never one record with another:
    /// BLASTX's, whose reader takes none, and a record whose id is generated or local `Subject_N`,
    /// which the reports show another way.
    ids: [HashMap<u64, Option<RecordMark>>; 2],
    /// The keys of the ids that the subjects' ids match weakly (`weak_keys`), for a query read
    /// after them (`pssm_search` reads the subjects first).
    subjects_find: HashSet<u64>,
}

impl IdScope {
    /// A scope with the ids added so far, for a read that the search repeats later (BLASTX's reads
    /// of the query file before the search): it refuses the record the search will refuse and
    /// leaves this scope as it is.
    pub fn copy(&self) -> Self {
        let records = self
            .records
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        Self {
            records: Mutex::new(records.clone()),
        }
    }

    /// LOSAT's refusal of a record with the ids `ids` and the mark `mark` when a record of the other
    /// role has one of the ids and is not the same record, or one of the other kind (`version_keys`,
    /// `name_keys`), or when the id of a subject matches a query's weakly (`weak_keys`, as for a
    /// database sequence); else that record, if there is one. Adds the ids.
    pub fn add_record(
        &self,
        ids: &[ParsedSeqId],
        mark: Option<RecordMark>,
        role: &str,
        program: &str,
    ) -> anyhow::Result<Option<SharedRecord>> {
        let mut records = self
            .records
            .lock()
            .unwrap_or_else(|error| error.into_inner());
        let Records {
            ids: [queries, subjects],
            subjects_find,
        } = &mut *records;
        let query = role == "query";
        let (own, other) = if query {
            (queries, subjects)
        } else {
            (subjects, queries)
        };
        let mut shared = None;
        let (mut keys, mut kinds, mut weak) = (Vec::new(), Vec::new(), Vec::new());
        for id in ids {
            keys.clear();
            scope_keys(id, &mut keys);
            let versions = version_keys(id);
            let names = name_keys(id);
            let found = keys.iter().find_map(|key| other.get(key));
            kinds.clear();
            kind_keys(id, &mut kinds);
            weak.clear();
            if !query {
                weak_keys(id, &mut weak);
            }
            // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
            // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1500-1507
            // NCBI's lookup of a subject's id meets the query data source first and the query
            // there that the id matches weakly, as a database sequence's does, and NCBI shows that
            // query for the subject (NCBI 2.17.0: of a `pir` or `prf` accession alone, a query's
            // name alone; line RG-XT item X7-2l probe). Not the other way: a subject that a query's
            // id matches weakly is written (the query's lookup finds the query itself first).
            let found_weakly = if query {
                kinds.iter().any(|key| subjects_find.contains(key))
            } else {
                weak.iter().any(|key| other.contains_key(key))
            };
            // The same accession with and without a version, or name with and without an
            // accession, is another id, whatever the record, and so is an id found weakly.
            let other_kind = versions.is_some_and(|(_, kind)| other.contains_key(&kind))
                || names.is_some_and(|(_, kind)| other.contains_key(&kind))
                || found_weakly;
            if found.is_some() || other_kind {
                let copy = found
                    .copied()
                    .flatten()
                    .zip(mark)
                    .filter(|(theirs, mine)| !other_kind && theirs.digest == mine.digest);
                let Some((theirs, mine)) = copy else {
                    let mut fasta = Vec::new();
                    label::fasta(id, &mut fasta);
                    anyhow::bail!(
                        "a query and a subject record have the Seq-id {} under -parse_deflines \
                         (NCBI BLAST+ shows them as one sequence); this is not supported by \
                         LOSAT's {program}",
                        String::from_utf8_lossy(&fasta)
                    );
                };
                shared = Some(SharedRecord {
                    lowercase: theirs.lowercase || mine.lowercase,
                });
            }
            own.extend(keys.iter().chain(&kinds).map(|&key| (key, mark)));
            subjects_find.extend(weak.iter().copied());
        }
        Ok(shared)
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
    let accession = text.accession.is_some();
    Some((
        name_kind_key(&name, accession),
        name_kind_key(&name, !accession),
    ))
}

/// The key of the name `name` (in upper case) of a text Seq-id with or without an accession
/// (`name_keys`).
fn name_kind_key(name: &[u8], accession: bool) -> u64 {
    let mut hasher = DefaultHasher::new();
    (b"name kind", accession, name).hash(&mut hasher);
    hasher.finish()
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
/// with an accession, the name alone; for a name alone, the name with an accession; for a `pir` or
/// `prf` accession alone, that text as a name of an id with nothing else (`eOnlyName`: not `sp||X`,
/// whose release NCBI's reader sets; line RG-XT item X7-2l probe); in any letter case and across
/// the alternatives
/// (`CSeq_id_Mapper::GetMatchingHandles` asks every text tree), without the release that NCBI also
/// compares for a name (a superset). A sequence that holds one of them has it among
/// its `kind_keys`. NCBI 2.17.0 shows a query read with `-parse_deflines` that has one for a
/// reported database sequence, and, where it reads the reported sequences one by one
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
    keys.extend(name_keys(id).map(|(_, other)| other));
    if let (ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_), Some(accession), None, None, None) =
        (id, &text.accession, text.version, &text.name, &text.release)
    {
        keys.push(only_name_key(&upper_part(accession, &mut [0; KEY_PART])));
    }
}

/// Adds to `keys` the keys of `id` that `weak_keys` gives for the ids that find it.
pub(crate) fn kind_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    keys.extend(version_keys(id).map(|(own, _)| own));
    keys.extend(name_keys(id).map(|(own, _)| own));
    if let Some(text) = id.textseq() {
        if let (Some(name), None, None, None) =
            (&text.name, &text.accession, text.version, &text.release)
        {
            keys.push(only_name_key(&upper_part(name, &mut [0; KEY_PART])));
        }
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
