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
//!   ([`weak_keys`], [`kind_keys`], [`version_keys`], [`name_held_keys`], [`match_form`]; with
//!   `defline_set::scope_keys`, an id's own key): the Bioseq that NCBI's scope finds for an id, by
//!   the id itself or weakly.
//!
//! The questions of a reported subject against the queries of its scope (whether the scope finds
//! it as a query, by its own or a weak key, and by its display id) come here too (lines XT X7-2,
//! RG-KB X7-3). `seqid::id_scope` re-exports the scope's keys for its callers. An id's less
//! specific forms ([`matching_ids`], `CSeq_id::GetMatchingIds`) and the ids that a Seq-loc mapper
//! without a scope takes for one sequence ([`mapper_synonyms`]: BLASTX and TBLASTN `-subject`'s
//! remap of their alignments; line RG-X item X7-1w), a question other than [`matches()`]'s, come
//! here too.

use std::collections::{HashMap, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};

use super::defline_set::{
    compare, general_id_match, local_str_match, object_str_match, scope_keys, upper_part, Sic,
    KEY_PART,
};
use super::mask_handle::mask_handle_key;
use super::model::{Dbtag, ObjectId, ParsedSeqId, PdbSeqId, TextseqId};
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
    let name = part_hasher(NAME_KIND, &upper_part(text.name.as_ref()?, &mut buf));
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

/// The label of the keys of a name (`name_kind_key`).
const NAME_KIND: &[u8] = b"name kind";

/// The label of the keys of `version_keys`.
const VERSION_KIND: &[u8] = b"version kind";

/// The hasher of the part `part` (in upper case) of a text Seq-id under the label `label`
/// (`NAME_KIND`, `VERSION_KIND`), from which `part_key` finishes each key of that part: the label
/// and the part are hashed once for all of them.
fn part_hasher(label: &[u8], part: &[u8]) -> DefaultHasher {
    let mut hasher = DefaultHasher::new();
    (label, part).hash(&mut hasher);
    hasher
}

/// The key of the part of the hasher `part` (`part_hasher`) in the form `form`: its kind of
/// version (`version_keys`), or its kind of accession and a release (`name_kind_key`).
fn part_key(part: &DefaultHasher, form: impl Hash) -> u64 {
    let mut hasher = part.clone();
    form.hash(&mut hasher);
    hasher.finish()
}

/// The key of the name of the hasher `name` (`part_hasher` of the name in upper case under
/// `NAME_KIND`) of a text Seq-id with or without an accession, as held with the release `release`
/// ([`name_held_keys`]) or asked for by an id that finds it ([`name_find_keys`]).
fn name_kind_key(name: &DefaultHasher, accession: bool, release: NameRelease<'_>) -> u64 {
    part_key(name, (accession, release))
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
    let name = part_hasher(NAME_KIND, &upper_part(name, &mut buf));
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
    let name = part_hasher(NAME_KIND, &upper_part(name, &mut buf));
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
// (`name_find_keys`); for a `pir` or `prf` accession alone (1480-1487 packed), the ids of that
// name with no accession, version or release (`eOnlyName`, 1385-1390).
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:2786-2792 (`sp|` and `tr|` set a release)
/// Adds to `keys` the keys (`version_keys`, [`name_held_keys`]) of the text Seq-ids that NCBI's
/// scope finds by `id` where no sequence it holds has `id` itself (`GetMatchingHandles` with
/// `eAllowWeakMatch`): for an accession without a version, that accession with one; for a name,
/// that name as [`name_find_keys`] takes it (with an accession, a name alone; alone, any other id
/// of that name; with NCBI's rule of releases); for a `pir` or `prf` accession alone, that text as
/// the name of an id with nothing else, as NCBI's `eOnlyName` finds it (not `sp||X`, whose release
/// NCBI's reader sets; line RG-XT probe x72l). NCBI skips that lookup for an accession that packs
/// when its tree holds an unpacked accession of the same prefix; the key still finds the name
/// there, so LOSAT refuses where NCBI writes, never the other way. In any letter case and across
/// the alternatives (`CSeq_id_Mapper::GetMatchingHandles` asks every text tree). A sequence that
/// holds one of them has it among its `kind_keys`. NCBI 2.17.0 shows a query read with
/// `-parse_deflines` that has one for a reported database sequence, and, where it reads the
/// reported sequences one by one (`PRE_FETCH_SEQS_LIMIT`), another reported sequence read before
/// (probe of line DBID N2c, `blastdb-ids-20261021/R/weak/p1.out`). Not the other way: `gb|X|` for
/// `gb|X.1|`, `pir|ABCD|` for `pir||ABCD`.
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
            &part_hasher(NAME_KIND, &upper_part(accession, &mut [0; KEY_PART])),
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
    let accession = part_hasher(
        VERSION_KIND,
        &upper_part(text.accession.as_ref()?, &mut buf),
    );
    let versioned = text.version.is_some();
    Some((
        part_key(&accession, versioned),
        part_key(&accession, !versioned),
    ))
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

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3268-3388
// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:67-90
// NCBI reference (598d8ae6): c++/src/objects/general/Dbtag.cpp:166-173
/// `CSeq_id::GetMatchingIds`: the less specific ids that `id` also stands for. A Textseq-id with
/// an accession and a version, name or release gives its accession alone; with a version and a
/// name or release, also its accession and version; with a name, the name alone, and where it has
/// a version or release, the name with its release (if it has one) and the accession with the
/// name; with both a version and a release, also the accession and version with the name and the
/// accession with the name and release. A Textseq-id with no accession but a name and a version or
/// release gives the name alone and, with both, the name with its release. All keep `id`'s
/// alternative (`sp||N` gives no `gb` id, and `tr||N`, with the release "unreviewed", gives
/// `sp||N` without a release, not `sp||N` with "reviewed"). A PDB id with a release date gives it
/// without one; a local id or a `general` id's tag, an integer as its decimal string and a string
/// that `NStr::StringToNonNegativeInt` reads as more than 0, without a first `0` or `+`, as that
/// integer (the database of a `general` id is kept as written). The other alternatives give none.
pub(crate) fn matching_ids(id: &ParsedSeqId) -> Vec<ParsedSeqId> {
    let mut matches = Vec::new();
    if let Some(text) = id.textseq() {
        let keep = |on: bool, value: &Option<Vec<u8>>| if on { value.clone() } else { None };
        let mut push = |accession: bool, version: bool, name: bool, release: bool| {
            let mut matching = id.clone();
            *matching.textseq_mut().expect("a Textseq-id") = TextseqId {
                accession: keep(accession, &text.accession),
                version: if version { text.version } else { None },
                name: keep(name, &text.name),
                release: keep(release, &text.release),
            };
            matches.push(matching);
        };
        let (a, v, n, r) = (
            text.accession.is_some(),
            text.version.is_some(),
            text.name.is_some(),
            text.release.is_some(),
        );
        if a && (v || n || r) {
            push(true, false, false, false);
            if v && (n || r) {
                push(true, true, false, false);
            }
            if n {
                push(false, false, true, false);
                if v || r {
                    if r {
                        push(false, false, true, true);
                    }
                    push(true, false, true, false);
                    if v && r {
                        push(true, true, true, false);
                        push(true, false, true, true);
                    }
                }
            }
        } else if n && (v || r) {
            push(false, false, true, false);
            if v && r {
                push(false, false, true, true);
            }
        }
        return matches;
    }
    match id {
        ParsedSeqId::Pdb(pdb) if pdb.rel.is_some() => {
            matches.push(ParsedSeqId::Pdb(PdbSeqId {
                rel: None,
                ..pdb.clone()
            }));
        }
        ParsedSeqId::General(dbtag) => {
            if let Some(tag) = matching_object_id(&dbtag.tag) {
                matches.push(ParsedSeqId::General(Dbtag {
                    db: dbtag.db.clone(),
                    tag,
                }));
            }
        }
        ParsedSeqId::Local(tag) => {
            if let Some(tag) = matching_object_id(tag) {
                matches.push(ParsedSeqId::Local(tag));
            }
        }
        _ => {}
    }
    matches
}

// NCBI reference (598d8ae6): c++/src/objects/general/Object_id.cpp:67-90
/// `CObject_id::SetAsMatchingTo`: an integer's decimal string; a string's integer where
/// `NStr::StringToNonNegativeInt` reads more than 0 and the string starts with neither `0` nor `+`.
fn matching_object_id(tag: &ObjectId) -> Option<ObjectId> {
    match tag {
        ObjectId::Id(id) => Some(ObjectId::Str(id.to_string().into_bytes())),
        ObjectId::Str(text) => {
            let id = crate::ncbi_str::string_to_non_negative_int(text);
            (id > 0 && !matches!(text[0], b'0' | b'+')).then_some(ObjectId::Id(id))
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_mapper_base.cpp:2259-2280
// NCBI reference (598d8ae6): c++/include/objects/seq/seq_loc_mapper_base.hpp:1295-1303
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:466-492
/// Whether a `CSeq_loc_Mapper_Base` with no scope (no other synonyms) that maps the location of
/// the sequence `b` takes the other row `a` of an alignment it maps for `b`'s sequence, one
/// `CSeq_id_Handle` ([`super::mask_handle::mask_handle_key`]) standing for the other:
/// `CollectSynonyms` gives `b`'s handle and those of its [`matching_ids`] to `b`, so `a` is `b`
/// where `a`'s handle is among them; else `a` gets its own handle and those of its matching ids,
/// even where `b` had one of them, so `b` is `a` where `b`'s handle is one of `a`'s matching ids.
/// Symmetric. So `ref|NP_1|` and `ref|NP_1.1|`, `emb|AB000005|` and `gb|AB000005.1|` (an accession
/// alone that packs is one handle in GenBank, EMBL and DDBJ), `sp||N` and `sp|P1.1|N` are one;
/// `tr||N` and `sp||N` (the releases "unreviewed" and "reviewed", whose matching ids meet only in
/// `sp||N` without a release), `sp|P1|` and `sp|P1.1|` (FASTA's `sp|` sets the release, which the
/// matching accession drops) and `gb|X1.1|` and `tpg|X1.1|` (two trees) are not, though
/// `CSeq_id::Match` takes each pair for one. A `giim` id is not taken for another here; none
/// reaches this: a record with one is refused when it is read
/// (`blastinput::fasta_reader::believed::refused_id`).
pub(crate) fn mapper_synonyms(a: &ParsedSeqId, b: &ParsedSeqId) -> bool {
    let handle = |id: &ParsedSeqId| mask_handle_key(id).ok().flatten();
    let (Some(a_handle), Some(b_handle)) = (handle(a), handle(b)) else {
        return false;
    };
    let among = |id: &ParsedSeqId, wanted: &[u8]| {
        matching_ids(id)
            .iter()
            .any(|matching| handle(matching).as_deref() == Some(wanted))
    };
    a_handle == b_handle || among(b, &a_handle) || among(a, &b_handle)
}

#[cfg(test)]
#[path = "relation_tests.rs"]
mod tests;
