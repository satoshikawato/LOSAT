//! How two Seq-ids relate, as NCBI's formatters and its scope ask it: the one owner of these
//! questions (line RG-KB item 12d; decisions KB-12c-3 and XT-X7-split-1 of
//! `remaining-gaps-20261112/DECISIONS.md`).
//!
//! - The scope's finding: [`scope_finds`], [`ScopeIndex`] and the keys they index
//!   ([`weak_keys`], [`kind_keys`], [`version_keys`], [`name_keys`], [`match_form`]; with
//!   `defline_set::scope_keys`, an id's own key): the Bioseq that NCBI's scope finds for an id, by
//!   the id itself or weakly.
//!
//! `CSeq_id::Match` of the Seq-ids of two reported sequences (an alignment row's and a mask's, line
//! RG-KB item 12d) and the questions of a reported subject against the queries of its scope
//! (whether the scope finds it as a query, by its own or a weak key, and by its display id) come
//! here too (lines XT X7-2, RG-KB X7-3). `seqid::id_scope` re-exports the scope's keys for its
//! callers.

use std::collections::{HashMap, HashSet};
use std::hash::{DefaultHasher, Hash, Hasher};

use super::defline_set::{scope_keys, upper_part, KEY_PART};
use super::model::{ObjectId, ParsedSeqId};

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

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1251-1290
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1356-1394
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1507
/// Whether NCBI's weak match surely takes the query's id `query` for the reported Seq-align id
/// `reported` (`FindMatch` with `eAllowWeakMatch`): the exact rule of the pair, which the keys of
/// [`weak_keys`] widen. By the accession (`x_FindMatchByAcc`, any letter case): the same
/// accession, of any version where `reported` has none. By the name (`x_FindMatchByName`): the
/// same name unless both have an accession, and where `reported` has a release (`sp|` and `tr|`
/// ids), the same release on `query`'s id, or none on a `sp|` id where the release is `reviewed`
/// or `unreviewed` (the release that the keys leave out: `sp|P0C000|NAMEA_HUMAN` does not take
/// `gb||NAMEA_HUMAN`, review 1 of line XT item X7-2a-1, B1). For a `pir` or `prf` accession alone,
/// an id with that name and nothing else where the accession does not pack (NCBI skips that
/// lookup for one that packs when its tree holds an unpacked accession of the same prefix, which
/// the queries alone do not show: not sure). A reader that writes the query that a weak find
/// gives (`report::query_bioseq::FoundShown::note`) asks this; refusals ask the keys alone.
pub(crate) fn weak_match_holds(reported: &ParsedSeqId, query: &ParsedSeqId) -> bool {
    let (Some(text), Some(held)) = (reported.textseq(), query.textseq()) else {
        return false;
    };
    let same = |a: &Option<Vec<u8>>, b: &Option<Vec<u8>>| matches!((a, b), (Some(a), Some(b)) if a.eq_ignore_ascii_case(b));
    if same(&text.accession, &held.accession)
        && text
            .version
            .is_none_or(|version| held.version == Some(version))
    {
        return true;
    }
    if same(&text.name, &held.name) && (text.accession.is_none() || held.accession.is_none()) {
        let release_holds = match (&text.release, &held.release) {
            (None, _) => true,
            (Some(release), Some(held_release)) => release == held_release,
            (Some(release), None) => {
                matches!(query, ParsedSeqId::Swissprot(_))
                    && matches!(release.as_slice(), b"reviewed" | b"unreviewed")
            }
        };
        if release_holds {
            return true;
        }
    }
    matches!(reported, ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_))
        && text.version.is_none()
        && text.name.is_none()
        && text.release.is_none()
        && held.accession.is_none()
        && held.version.is_none()
        && held.release.is_none()
        && same(&text.accession, &held.name)
        && !super::mask_handle::textseq_packs(text)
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
#[derive(Clone, Debug, Default)]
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
        let mut own = Vec::new();
        scope_keys(id, &mut own);
        // The weak keys are made only where no own key finds a Bioseq (`finds_keys` asks them
        // then alone).
        let mut weak = Vec::new();
        if !own.iter().any(|key| self.own.contains_key(key)) {
            weak_keys(id, &mut weak);
        }
        self.finds_keys(&own, &weak).0
    }

    /// `finds` of an id whose own keys (`defline_set::scope_keys`) are `own` and the keys of the
    /// ids that it matches weakly (`weak_keys`) are `weak`, made once by the caller
    /// ([`ReportedKeys`]): the Bioseqs found, and whether they are found weakly (no own key finds
    /// one).
    pub(crate) fn finds_keys(&self, own: &[u64], weak: &[u64]) -> (Vec<usize>, bool) {
        let found = Self::found(&self.own, own);
        if !found.is_empty() {
            return (found, false);
        }
        (Self::found(&self.weak, weak), true)
    }

    /// Adds the Bioseqs of `other`, each numbered `offset` after its number there (`offset` not
    /// below a Bioseq of this data source).
    fn extend(&mut self, other: &ScopeIndex, offset: usize) {
        for (map, other) in [(&mut self.own, &other.own), (&mut self.weak, &other.weak)] {
            for (&key, items) in other {
                for &item in items {
                    Self::insert(map, &[key], item + offset);
                }
            }
        }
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

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (the reader
// adds each query to its scope, priority 9, before the BLAST database loader, priority 80)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866 (a record writer
// looks the reported sequence up once, by its Seq-align id)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498 (the
// description lines look the display id up again)
/// The keys by which NCBI's scope looks a reported sequence up among the queries of its scope
/// ([`QueryIndex::found`], [`QueryIndex::display_found`]), made once per reported sequence
/// (`report::db_subject::ParsedSubject::reported_keys`): its Seq-align id's own keys and the keys
/// of the ids that it matches weakly, its display id's alike (the description lines' second
/// lookup), and of a local string Seq-align id the number `N` of `lcl|Query_N` and its spelling.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReportedKeys {
    /// The Seq-align id's own keys (`defline_set::scope_keys`).
    pub(crate) own: Vec<u64>,
    /// The keys of the ids that the Seq-align id matches weakly ([`weak_keys`]).
    pub(crate) weak: Vec<u64>,
    /// The display id's own keys.
    pub(crate) display: Vec<u64>,
    /// The keys of the ids that the display id matches weakly.
    pub(crate) display_weak: Vec<u64>,
    /// The number `N` of a Seq-align id `lcl|Query_N` in any letter case ([`generated_number`]).
    pub(crate) generated: Option<usize>,
    /// The key of the letters of a local string Seq-align id as they are (`spelling_key`).
    pub(crate) spelling: Option<u64>,
}

impl ReportedKeys {
    /// The keys of a reported sequence whose Seq-align id is `alignment` and whose display id (of
    /// its description line) is `display`.
    pub(crate) fn of(alignment: &ParsedSeqId, display: Option<&ParsedSeqId>) -> Self {
        let mut keys = Self::default();
        scope_keys(alignment, &mut keys.own);
        weak_keys(alignment, &mut keys.weak);
        if let Some(display) = display {
            scope_keys(display, &mut keys.display);
            weak_keys(display, &mut keys.display_weak);
        }
        if let ParsedSeqId::Local(ObjectId::Str(text)) = alignment {
            keys.generated = generated_number(alignment);
            keys.spelling = Some(spelling_key(text));
        }
        keys
    }
}

/// What NCBI's scope finds for a reported sequence's id among the queries of its scope
/// ([`QueryIndex::found`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Found {
    /// The query `item` (its number in the [`QueryIndex`]), by an id that the scope takes for the
    /// reported one (`weak`: one that the reported id matches weakly).
    Query { item: usize, weak: bool },
    /// Several queries, alike (NCBI takes the better weak match or throws its conflict of TSEs;
    /// LOSAT refuses them).
    Several { weak: bool },
    /// In outfmt 5 where the caller does not have the later records: the generated id of a later
    /// batch's query, which NCBI's kept scope then searches as the reported sequence (probe
    /// `b1.bp.q2x.f5` of line RG item X7-1, 2026-11-27).
    Later,
}

impl Found {
    /// Whether the scope finds the query or queries weakly (`Later`: by the id itself).
    pub(crate) fn weak(self) -> bool {
        match self {
            Found::Query { weak, .. } | Found::Several { weak } => weak,
            Found::Later => false,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
/// The queries of one scope of NCBI's (a batch's, or in outfmt 5 the run's) as its scope finds
/// them for a reported sequence (the one owner of that answer, line XT item X7-2a-1): their ids
/// by their keys ([`ScopeIndex`]; under `-parse_deflines` the ids that the reports show, else the
/// generated local ids `lcl|Query_N` of the records or a PSSM query's ids), the spellings of the
/// generated local ids, and the numbers `N` of the later batches' generated ids (`later`).
#[derive(Clone, Debug, Default)]
pub(crate) struct QueryIndex {
    shown: ScopeIndex,
    /// The number of the next query (`add`).
    len: usize,
    spellings: HashSet<u64>,
    later: Option<std::ops::Range<usize>>,
}

impl QueryIndex {
    /// The queries `items` (each its number, not below one before, and an id).
    pub(crate) fn of_shown<'r>(items: impl IntoIterator<Item = (usize, &'r ParsedSeqId)>) -> Self {
        let mut index = Self::default();
        for (item, id) in items {
            index.add(item, id);
        }
        index
    }

    /// Adds the id `id` of the query `item` (not below a query added before).
    pub(crate) fn add(&mut self, item: usize, id: &ParsedSeqId) {
        self.shown.add(item, id);
        self.len = self.len.max(item + 1);
    }

    /// Adds the letters `text` of a generated local id of a query as its record spells it
    /// (`spells`).
    pub(crate) fn add_spelling(&mut self, text: &[u8]) {
        self.spellings.insert(spelling_key(text));
    }

    /// These queries with the numbers `N` of the generated ids `Query_N` of the later batches'
    /// queries `later` (outfmt 5 where the caller does not have their records; `None`: none).
    pub(crate) fn with_later(self, later: Option<std::ops::Range<usize>>) -> Self {
        Self { later, ..self }
    }

    /// Adds the queries of `other`, numbered after these.
    pub(crate) fn extend(&mut self, other: &QueryIndex) {
        self.shown.extend(&other.shown, self.len);
        self.len += other.len;
        self.spellings.extend(other.spellings.iter().copied());
    }

    /// What the scope finds among these queries for a reported sequence with the keys `keys` by
    /// its Seq-align id (the record writers' lookup); `None`: the BLAST database loader answers.
    pub(crate) fn found(&self, keys: &ReportedKeys) -> Option<Found> {
        Self::of_items(self.shown.finds_keys(&keys.own, &keys.weak)).or_else(|| {
            let later = self.later.as_ref()?;
            keys.generated
                .filter(|number| later.contains(number))
                .map(|_| Found::Later)
        })
    }

    /// What the scope finds among these queries by the display id of a reported sequence with the
    /// keys `keys` (the description lines' second lookup).
    pub(crate) fn display_found(&self, keys: &ReportedKeys) -> Option<Found> {
        Self::of_items(self.shown.finds_keys(&keys.display, &keys.display_weak))
    }

    fn of_items((items, weak): (Vec<usize>, bool)) -> Option<Found> {
        match items[..] {
            [] => None,
            [item] => Some(Found::Query { item, weak }),
            _ => Some(Found::Several { weak }),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-840, 522-530 (the
    // subject's ids are those of the Bioseq that the scope finds by the Seq-align id)
    /// Whether a generated local id of these queries (`add_spelling`; a later batch's query, whose
    /// record spells it `Query_N`) has the letters of the local string Seq-align id of a reported
    /// sequence with the keys `keys` as they are: the reports that show the found query's id show
    /// the sequence's own there (review 2 of line RG item X7-1, B1: a sequence `lcl|query_1` shows
    /// as `Query_1`).
    pub(crate) fn spells(&self, keys: &ReportedKeys) -> bool {
        let Some(spelling) = keys.spelling else {
            return false;
        };
        self.spellings.contains(&spelling)
            || keys.generated.is_some_and(|number| {
                self.later
                    .as_ref()
                    .is_some_and(|later| later.contains(&number))
                    && spelling == spelling_key(format!("Query_{number}").as_bytes())
            })
    }
}

/// The number `N` of a local Seq-id `Query_N` as NCBI's scope finds a generated id: a local string
/// id in any case (`defline_set::scope_keys`), `N` decimal without a leading zero.
pub(crate) fn generated_number(id: &ParsedSeqId) -> Option<usize> {
    let ParsedSeqId::Local(ObjectId::Str(text)) = id else {
        return None;
    };
    let digits = text
        .get(..6)
        .filter(|prefix| prefix.eq_ignore_ascii_case(b"query_"))
        .map(|_| &text[6..])?;
    if digits.is_empty() || digits[0] == b'0' || !digits.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(digits).ok()?.parse().ok()
}

/// No NCBI counterpart: the key of the letters of a local string id as they are, by which
/// [`QueryIndex::spells`] tells a generated id's spelling (tagged apart from
/// `defline_set::scope_keys`' keys).
fn spelling_key(text: &[u8]) -> u64 {
    let mut hasher = DefaultHasher::new();
    [b"spelling".as_slice(), text].hash(&mut hasher);
    hasher.finish()
}

#[cfg(test)]
#[path = "relation_tests.rs"]
mod tests;
