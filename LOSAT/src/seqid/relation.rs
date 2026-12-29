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
//! - The scope's finding: [`loaded_find`], [`ScopeIndex`] and the keys they index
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

use std::cell::OnceCell;
use std::collections::HashSet;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::num::NonZeroUsize;

use rustc_hash::{FxHashMap, FxHasher};

use super::defline_set::{
    compare, general_id_match, local_str_match, object_id_number, object_str_match, scope_keys,
    scope_keys_with, upper_part, Sic, KEY_PART,
};
use super::mask_handle::{
    compact_handle_key_into, handle_tree, mask_handle_key, textseq_pack_prefix, with_handle_key,
    with_object_handle_key, with_textseq_handle_key, ObjectTagRef, UnpackedAccessions, TEXT_TREES,
};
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

/// The two releases that NCBI's FASTA reader sets on Swiss-Prot (`sp|`, `tr|`).
const SWISSPROT_RELEASES: [&[u8]; 2] = [b"reviewed", b"unreviewed"];

/// The bit of the accession presence of a text Seq-id with a name (0 for any other id): bit 0
/// (`1`) for a name without an accession, bit 1 (`2`) for a name with an accession. Used by
/// [`ScopeIndex`] and `SeenIds` to skip opposite-kind name lookups when no record of that kind
/// exists in the store.
pub(crate) fn name_kind_bit(id: &ParsedSeqId) -> u8 {
    match id.textseq() {
        Some(text) if text.name.is_some() => 1 << u8::from(text.accession.is_some()),
        _ => 0,
    }
}

/// For a text Seq-id with a name, the four keys of [`name_held_keys`] that any record of the same
/// name and the opposite accession presence (`!accession`) can hold, whatever its release:
/// `Any`, `Is("reviewed")`, `Is("unreviewed")`, and `SwissprotWithout`. The two ids of two records
/// that share one have the same name with and without an accession, which LOSAT's checks of two
/// records of one role refuse (`fasta_reader::believed`, `query_batch::QueryScope`; a query and a
/// subject, `id_scope`'s `add_record`, by [`weak_keys`]). NCBI's scope finds `gb|AAA00007.1|NAMEA`
/// by `gb||NAMEA`, though `scope_keys` tells them apart and `gb|AAA00008.1|NAMEA` is another
/// sequence (probe of the review of DECISIONS 15, 2026-11-02).
pub(crate) fn name_other_kind_keys(id: &ParsedSeqId) -> Option<[u64; 4]> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let name = part_hasher(NAME_KIND, &upper_part(text.name.as_ref()?, &mut buf));
    let other = text.accession.is_none();
    Some([
        name_kind_key(&name, other, NameRelease::Any),
        name_kind_key(&name, other, NameRelease::Is(SWISSPROT_RELEASES[0])),
        name_kind_key(&name, other, NameRelease::Is(SWISSPROT_RELEASES[1])),
        name_kind_key(&name, other, NameRelease::SwissprotWithout),
    ])
}

/// Whether a store of ids whose name kinds are `kinds` ([`name_kind_bit`] of each id, or'ed) has
/// the same name as `id` with the opposite accession presence, whatever its release: a key of
/// [`name_other_kind_keys`] of `id` that `holds` finds there, asked only where the store has ids
/// of that kind. The one form of that question of a store ([`ScopeIndex`]) and of a query scope's
/// reader, which asks the run's scope before its part too (`query_batch::QueryScope`).
pub(crate) fn holds_other_name_kind(
    kinds: u8,
    id: &ParsedSeqId,
    mut holds: impl FnMut(u64) -> bool,
) -> bool {
    let bit = name_kind_bit(id);
    if bit == 0 || kinds & (bit ^ 0b11) == 0 {
        return false;
    }
    name_other_kind_keys(id).is_some_and(|keys| keys.iter().any(|&key| holds(key)))
}

/// The release of a held name that a finding id asks for ([`name_kind_key`]).
#[derive(Clone, Copy, Hash)]
enum NameRelease<'a> {
    /// Any release other than the two FASTA Swiss-Prot releases, or none outside the Swiss-Prot
    /// tree.
    Any,
    /// This release, as written (NCBI compares it byte for byte).
    Is(&'a [u8]),
    /// None, in the Swiss-Prot tree: what the release "reviewed" or "unreviewed" also finds.
    SwissprotWithout,
    /// A name with no accession, version or release, in this handle tree (`handle_tree`): what a
    /// `pir` or `prf` accession alone finds (`eOnlyName`), in each tree that NCBI's blocker rule
    /// leaves open ([`NameBlockers`]).
    OnlyName(u8),
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// What a lookup knows of the unpacked accessions that NCBI's text trees hold when it runs
/// (`mask_handle::UnpackedAccessions`), which decide whether a tree matches a `pir` or `prf`
/// accession alone that packs to an id of that name alone (`FindMatch` goes to the tree's
/// accessions and returns where one starts with the packed prefix: [`weak_keys_with`],
/// [`weak_match_holds_with`]).
#[derive(Clone, Copy, Debug)]
pub(crate) enum NameBlockers<'a> {
    /// Not known: the keys keep every tree's match ([`weak_keys`], a superset), the exact rule
    /// none where the accession packs ([`weak_match_holds`]: not sure). The search programs'
    /// lookups (`algorithm::common::database`, `report::db_subject`, `report::query_bioseq`,
    /// `blastinput::query_batch`) ask so, and [`loaded_find`], which tests the skip on the
    /// loaded sequence's own ids alone (`LoadedFind::Unsure` where the run's other handles
    /// decide).
    Unknown,
    /// The handles' unpacked accessions as they were at the moment of the lookup
    /// (`UnpackedAccessions::now` then): a tree that held one of the packed prefix finds no name.
    Known(&'a UnpackedAccessions, u32),
}

impl NameBlockers<'_> {
    /// Whether NCBI's handle tree `tree` surely blocks (`Some(true)`), surely leaves open
    /// (`Some(false)`) or may block (`None`, `Unknown`) the name match of a `pir` or `prf`
    /// accession alone whose packed prefix (`mask_handle::textseq_pack_prefix`) is `prefix`
    /// (`None`: it does not pack, and nothing blocks it; [`only_name_lookup`]). Known handles
    /// answer only for a tree whose accessions they keep (`UnpackedAccessions::keeps`); of
    /// another they know nothing (`None`, line RG-KB item 12i-d2).
    fn blocks_packed(self, tree: u8, prefix: Option<&[u8]>) -> Option<bool> {
        let Some(prefix) = prefix else {
            return Some(false);
        };
        match self {
            NameBlockers::Unknown => None,
            NameBlockers::Known(held, moment) => held
                .keeps(tree)
                .then(|| held.blocks_until(tree, prefix, moment)),
        }
    }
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
/// Calls `emit` with each key by which an id finds the text Seq-id `id` by its name
/// ([`name_find_keys`]): one key for standard FASTA ids (`None`, `"reviewed"`, `"unreviewed"`,
/// or none in the Swiss-Prot tree), two for an ASN.1 id with another release (`Any` and
/// `Is(release)`), plus `OnlyName` for a name with no accession, version or release.
fn for_each_name_held_key(id: &ParsedSeqId, mut emit: impl FnMut(u64)) {
    let Some(text) = id.textseq() else {
        return;
    };
    let Some(name) = &text.name else {
        return;
    };
    let mut buf = [0; KEY_PART];
    let name = part_hasher(NAME_KIND, &upper_part(name, &mut buf));
    let accession = text.accession.is_some();
    match (text.release.as_deref(), id) {
        (Some(release), _) if SWISSPROT_RELEASES.contains(&release) => {
            emit(name_kind_key(&name, accession, NameRelease::Is(release)));
        }
        (Some(release), _) => {
            emit(name_kind_key(&name, accession, NameRelease::Any));
            emit(name_kind_key(&name, accession, NameRelease::Is(release)));
        }
        (None, ParsedSeqId::Swissprot(_)) => {
            emit(name_kind_key(
                &name,
                accession,
                NameRelease::SwissprotWithout,
            ));
        }
        (None, _) => {
            emit(name_kind_key(&name, accession, NameRelease::Any));
        }
    }
    if let Some(tree) = only_name_tree(id) {
        emit(name_kind_key(&name, false, NameRelease::OnlyName(tree)));
    }
}

/// The handle tree (`handle_tree`) of `id` where it is a text Seq-id with a name and no accession,
/// version or release, which a `pir` or `prf` accession alone finds by that name in that tree
/// (`NameRelease::OnlyName`).
fn only_name_tree(id: &ParsedSeqId) -> Option<u8> {
    let text = id.textseq()?;
    (text.name.is_some()
        && text.accession.is_none()
        && text.version.is_none()
        && text.release.is_none())
    .then(|| handle_tree(id))
}

/// Adds to `keys` the keys by which an id finds the text Seq-id `id` by its name
/// ([`for_each_name_held_key`]).
pub(crate) fn name_held_keys(id: &ParsedSeqId, keys: &mut impl Extend<u64>) {
    for_each_name_held_key(id, |key| keys.extend([key]));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1244-1248 and 1355-1393
/// Adds to `keys` the keys ([`name_held_keys`]) of the text Seq-ids that `id` finds by its name
/// (`x_FindMatchByName` with `id`): not where both have an accession; without a release, any
/// release (`Any`, `"reviewed"`, `"unreviewed"`, and `SwissprotWithout`); with a release, that
/// release, and, for "reviewed" or "unreviewed", none in the Swiss-Prot tree. So
/// `sp|P01001.1|NAMEA` (FASTA's `sp|` sets "reviewed") finds `sp||NAMEA`, neither `tr||NAMEA`
/// ("unreviewed") nor `gb||NAMEA`, which `gb|AAA00001.1|NAMEA` finds (probe of line RG-X item
/// X7-1w, relations R3name, R3rel, R3gb and R3x).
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
            None => {
                keys.push(name_kind_key(&name, accession, NameRelease::Any));
                for release in SWISSPROT_RELEASES {
                    keys.push(name_kind_key(&name, accession, NameRelease::Is(release)));
                }
                keys.push(name_kind_key(
                    &name,
                    accession,
                    NameRelease::SwissprotWithout,
                ));
            }
            Some(release) => {
                keys.push(name_kind_key(&name, accession, NameRelease::Is(release)));
                if SWISSPROT_RELEASES.contains(&release) {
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
/// NCBI's reader sets; line RG-XT probe x72l), in each handle tree. NCBI skips that lookup in a
/// tree for an accession that packs when the tree holds an unpacked accession of the same prefix
/// at the lookup (line RG-F3 item WKF: `blast_formatter` probes A2sL, B7L, K1L); these keys keep
/// every tree's (`NameBlockers::Unknown`, a superset: the callers that ask them alone refuse where
/// they find a name NCBI may skip, or ask `weak_match_holds`), [`weak_keys_with`] the trees that
/// the handles at the lookup leave open. In any letter case and across
/// the alternatives (`CSeq_id_Mapper::GetMatchingHandles` asks every text tree). A sequence that
/// holds one of them has it among its `kind_keys`. NCBI 2.17.0 shows a query read with
/// `-parse_deflines` that has one for a reported database sequence, and, where it reads the
/// reported sequences one by one (`PRE_FETCH_SEQS_LIMIT`), another reported sequence read before
/// (probe of line DBID N2c, `blastdb-ids-20261021/R/weak/p1.out`). Not the other way: `gb|X|` for
/// `gb|X.1|`, `pir|ABCD|` for `pir||ABCD`.
pub(crate) fn weak_keys(id: &ParsedSeqId, keys: &mut Vec<u64>) {
    weak_keys_with(id, NameBlockers::Unknown, keys);
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:186-215
/// [`weak_keys`] of a lookup whose handles' unpacked accessions are `blockers`: a `pir` or `prf`
/// accession alone that packs finds the name in the trees that they do not block alone
/// (`GetMatchingHandles` asks every text tree's `FindMatch`).
pub(crate) fn weak_keys_with(id: &ParsedSeqId, blockers: NameBlockers<'_>, keys: &mut Vec<u64>) {
    weak_keys_in(id, blockers, u32::MAX, keys);
}

/// [`weak_keys_with`] of a lookup in a data source whose name-alone keys are those of the handle
/// trees `trees` (bit `1 << tree`, `ScopeIndex::only_name_trees`): the name-alone keys of the
/// other trees, which find nothing there, are not made.
fn weak_keys_in(id: &ParsedSeqId, blockers: NameBlockers<'_>, trees: u32, keys: &mut Vec<u64>) {
    let Some(text) = id.textseq() else {
        return;
    };
    if text.version.is_none() {
        keys.extend(version_keys(id).map(|(_, versioned)| versioned));
    }
    name_find_keys(id, keys);
    if let Some((accession, prefix)) = only_name_lookup(id) {
        let mut open = TEXT_TREES
            .into_iter()
            .filter(|&tree| trees & (1 << tree) != 0)
            .peekable();
        if open.peek().is_none() {
            return;
        }
        let name = part_hasher(NAME_KIND, &upper_part(accession, &mut [0; KEY_PART]));
        for tree in open {
            if blockers.blocks_packed(tree, prefix) != Some(true) {
                keys.push(name_kind_key(&name, false, NameRelease::OnlyName(tree)));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// The accession of `id` and its packed prefix (`mask_handle::textseq_pack_prefix`; `None`: it
/// does not pack) where `id` is a `pir` or `prf` accession alone: the one lookup that finds an id
/// by its name alone in each handle tree (`eOnlyName`), and that a tree's unpacked accessions of
/// that prefix block ([`weak_keys_with`], [`weak_match_holds_with`]).
fn only_name_lookup(id: &ParsedSeqId) -> Option<(&[u8], Option<&[u8]>)> {
    let text = id.textseq()?;
    match (id, &text.accession, text.version, &text.name, &text.release) {
        (ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_), Some(accession), None, None, None) => {
            Some((accession, textseq_pack_prefix(text)))
        }
        _ => None,
    }
}

/// The name by which `id` finds or is found without an accession: of an id that has none, or the
/// accession of a `pir` or `prf` one alone ([`only_name_lookup`]).
pub(crate) fn name_alone(id: &ParsedSeqId) -> Option<&[u8]> {
    let text = id.textseq()?;
    match text.accession {
        None => text.name.as_deref(),
        Some(_) => only_name_lookup(id).map(|(name, _)| name),
    }
}

/// Whether the answer of a lookup of `id` can depend on the handles' unpacked accessions
/// (`NameBlockers`): a `pir` or `prf` accession alone that packs ([`only_name_lookup`]). No
/// other lookup asks them, so where no lookup of a pass is one, the order of that pass's
/// lookups and loads decides nothing (`blast_formatter`'s prefetch pieces).
pub(crate) fn asks_name_blockers(id: &ParsedSeqId) -> bool {
    only_name_lookup(id).is_some_and(|(_, prefix)| prefix.is_some())
}

/// Calls `emit` with each key of `id` that `weak_keys` gives for the ids that find it.
fn for_each_kind_key(id: &ParsedSeqId, mut emit: impl FnMut(u64)) {
    if let Some((own, _)) = version_keys(id) {
        emit(own);
    }
    for_each_name_held_key(id, emit);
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
/// the queries alone do not show: not sure; [`weak_match_holds_with`] where the handles are
/// known). A reader that writes the query that a weak find gives
/// (`report::query_bioseq::FoundShown::note`) asks this; refusals ask the keys alone.
pub(crate) fn weak_match_holds(reported: &ParsedSeqId, query: &ParsedSeqId) -> bool {
    weak_match_holds_with(reported, query, NameBlockers::Unknown)
}

/// [`weak_match_holds`] of a lookup whose handles' unpacked accessions are `blockers`: a `pir` or
/// `prf` accession alone that packs takes the name where the name's tree (`handle_tree` of
/// `query`) holds no unpacked accession of its prefix.
pub(crate) fn weak_match_holds_with(
    reported: &ParsedSeqId,
    query: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> bool {
    weak_match_with(reported, query, blockers) == Some(true)
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1507
/// NCBI's weak match of the pair of [`weak_match_holds_with`]: `Some(true)` where it surely takes
/// `query`'s id, `Some(false)` where it surely does not, and `None` where only the name lookup of
/// a `pir` or `prf` accession alone that packs would take it ([`only_name_match`]) and `blockers`
/// do not tell whether the name's tree blocks that lookup (`NameBlockers::Unknown`, or known
/// handles that do not keep that tree, [`NameBlockers::blocks_packed`]). [`AddedHandles::finds`]
/// keeps such a handle as one that may be in NCBI's set of matching handles.
pub(super) fn weak_match_with(
    reported: &ParsedSeqId,
    query: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> Option<bool> {
    let (Some(text), Some(held)) = (reported.textseq(), query.textseq()) else {
        return Some(false);
    };
    let same = |a: &Option<Vec<u8>>, b: &Option<Vec<u8>>| matches!((a, b), (Some(a), Some(b)) if a.eq_ignore_ascii_case(b));
    if same(&text.accession, &held.accession)
        && text
            .version
            .is_none_or(|version| held.version == Some(version))
    {
        return Some(true);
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
            return Some(true);
        }
    }
    only_name_match(reported, query).map_or(Some(false), |(tree, prefix)| {
        blockers.blocks_packed(tree, prefix).map(|blocks| !blocks)
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1507
/// Whether NCBI's scope can get a Bioseq with the ids `bioseq` for `id` by the name match of a
/// `pir` or `prf` accession alone (`eOnlyName`, [`only_name_match`]) where no id of it finds `id`
/// by its own keys: one of its ids has that name and nothing else (a database load built of the
/// line that holds `id` by its local form, `lcl|AB12|gb||AB12` for `pir|AB12|`; line RG-KB item
/// 12i-d2). The other weak matches of its ids are not excluded (`pir|AB12.1|` matches too: an
/// accession without a version matches each version of it, seq_id_tree.cpp:1469-1479); the scope
/// gets the same Bioseq whichever match finds it.
/// An accession that does not pack asks the name match too (NCBI BLAST+ 2.17.0 writes the Bioseq
/// of `lcl|ABCDE12|gb||ABCDE12` for `pir|ABCDE12|`, rows `kb12id2_al6_*`).
/// Whether the match holds is [`loaded_find`]'s.
pub(crate) fn found_by_name_alone(bioseq: &[ParsedSeqId], id: &ParsedSeqId) -> bool {
    bioseq
        .iter()
        .all(|held| !matches!(scope_find_keys(held, id), KeysFind::Own))
        && bioseq
            .iter()
            .any(|held| only_name_match(id, held).is_some())
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// Where `reported` is a `pir` or `prf` accession alone ([`only_name_lookup`]) and `query` an id
/// with that name and nothing else (`eOnlyName`): the handle tree of `query` (`handle_tree`) and
/// the accession's packed prefix (`None`: it does not pack), whose unpacked accessions in that
/// tree skip the match ([`NameBlockers`]).
fn only_name_match<'a>(
    reported: &'a ParsedSeqId,
    query: &ParsedSeqId,
) -> Option<(u8, Option<&'a [u8]>)> {
    let (accession, prefix) = only_name_lookup(reported)?;
    let held = query.textseq()?;
    (held.accession.is_none()
        && held.version.is_none()
        && held.release.is_none()
        && held
            .name
            .as_deref()
            .is_some_and(|name| name.eq_ignore_ascii_case(accession)))
    .then(|| (handle_tree(query), prefix))
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:301-311
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:99-103 and 1564-1572
/// `CSeq_id_Handle::IsBetter`: whether NCBI's scope takes the handle of the id `better` over that
/// of `other` among the handles that an id finds weakly (`CDataSource_ScopeInfo::x_GetSeqMatch`
/// skips a handle that the one it holds is better than): both in one tree
/// (`mask_handle::handle_tree`: GenBank, EMBL and DDBJ share one), and `better` a text Seq-id with
/// a version where `other` has none or a lower one. Ids of no text tree have no version.
fn better_handle(better: HandleRank, other: HandleRank) -> bool {
    better.tree == other.tree && better.version > other.version
}

/// What NCBI's walk of the handles that an id matches weakly asks of one ([`weak_match_ends_of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct HandleRank {
    /// `mask_handle::handle_tree`.
    pub(crate) tree: u8,
    /// `None` without one, as every id of no text tree is.
    pub(crate) version: Option<i32>,
    /// `mask_handle::mask_handle_order` of its packed value.
    pub(crate) order: u64,
}

impl HandleRank {
    pub(crate) fn of(id: &ParsedSeqId) -> Self {
        use super::mask_handle::{mask_handle_order, mask_handle_packed};
        Self {
            tree: handle_tree(id),
            version: id.textseq().and_then(|text| text.version),
            order: mask_handle_order(mask_handle_packed(id)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:193-200
/// The holder that NCBI's scope takes for an id that no Bioseq of a data source holds itself
/// (`CDataSource_ScopeInfo::x_GetSeqMatch`, `CDataSource::x_GetSeqMatch`), of `held`: the
/// distinct handles that the id matches weakly and a Bioseq of the data source holds, each with
/// its holder (`x_FindBestTSE` of that handle). The scope walks the handles in their order
/// (`GetMatchingHandles`, a set by `CSeq_id_Handle::operator<`) and takes each one that the one it
/// took before is not better than ([`better_handle`]), so a handle better than every other wins in
/// any order. That order is `mask_handle_order` of the packed values, then the memory address,
/// which no pure function knows: the handles of one packed value (every unpacked one) are walked
/// in each of their orders, and `None` where two orders end at two holders (`gb|X.1|` and
/// `tpg|X.2|`, two trees). The one owner of this choice: the archive's listed record
/// (`report::db_subject::archive_listed`), blast_formatter's `-subject` Bioseqs and loaded
/// database sequences (line DBID item s7wk-a11), the query Bioseqs added one by one
/// ([`AddedHandles::finds`], through [`weak_match_choice_of`]; decision KB-60-FOLD of line RG-KB),
/// the Bioseqs makeblastdb's feature lookups find (`writedb::asn_defline`, through
/// [`weak_match_ends`]; item wm-wdb of line RG-KB), and the database sequences that a run's scope
/// loaded (`report::db_subject::IdMatch::best`, through [`weak_match_ends_of`]).
pub(crate) fn weak_match_choice<T: Copy + PartialEq>(held: &[(&ParsedSeqId, T)]) -> Option<T> {
    weak_match_choice_of(held, |_| true)
}

/// [`weak_match_choice`] where NCBI's set of matching handles surely holds the handle `held[at]`
/// only where `sure(at)`: a handle that it may hold or not (a `pir` or `prf` name that
/// `weak_match_with` leaves open) is walked where the set holds it, so a holder is given only where
/// every such set ends the walk at it, and `None` also where a walk may take no handle.
pub(crate) fn weak_match_choice_of<T: Copy + PartialEq>(
    held: &[(&ParsedSeqId, T)],
    sure: impl Fn(usize) -> bool,
) -> Option<T> {
    let mut holders = weak_match_ends_of(&ranks(held), sure)
        .into_iter()
        .map(|at| at.map(|at| held[at].1));
    let first = holders.next()??;
    holders.all(|holder| holder == Some(first)).then_some(first)
}

/// Every holder at which NCBI's walk of [`weak_match_choice`] may end among `held` (every handle
/// sure), each once, in the order of `held`; `None` where the walk takes no handle (`held` is
/// empty). For makeblastdb's feature lookups (`writedb::asn_defline`), which keep every pick of a
/// tie rather than one holder.
pub(crate) fn weak_match_ends<T: Copy + PartialEq>(held: &[(&ParsedSeqId, T)]) -> Vec<Option<T>> {
    let mut ends = Vec::new();
    for at in weak_match_ends_of(&ranks(held), |_| true) {
        let holder = at.map(|at| held[at].1);
        if !ends.contains(&holder) {
            ends.push(holder);
        }
    }
    ends
}

fn ranks<T>(held: &[(&ParsedSeqId, T)]) -> Vec<HandleRank> {
    held.iter().map(|(id, _)| HandleRank::of(id)).collect()
}

/// The handles (positions in `held`, ascending) at which the walk of [`weak_match_choice_of`] may
/// end, `None` first where it may take none.
pub(crate) fn weak_match_ends_of(
    held: &[HandleRank],
    sure: impl Fn(usize) -> bool,
) -> Vec<Option<usize>> {
    let better = |a: usize, b: usize| better_handle(held[a], held[b]);
    let mut order: Vec<(u64, usize)> = held
        .iter()
        .enumerate()
        .map(|(at, handle)| (handle.order, at))
        .collect();
    order.sort_unstable();
    // The handles that the walk may have taken after the groups so far (`None`: none yet). A
    // group's members come in any order, each one that the set may hold (`!sure`) there or not.
    // After a handle better than `m`, every handle that the walk holds in `m`'s tree is better
    // than `m` (it takes only a handle that the one before is not better than), so the walk ends
    // at a member `m` exactly where the members that `m` is not better than can come first and
    // leave a handle not better than `m`: where another member is of another tree than `m` (walked
    // last of them, it leaves a handle of its tree), or where no sure member is better than `m` and
    // the one before is not either (the members that `m` is better than come after it). It ends at
    // the one before where that one is better than every sure member.
    let mut taken: Vec<Option<usize>> = vec![None];
    for group in order.chunk_by(|a, b| a.0 == b.0) {
        let members = || group.iter().map(|&(_, at)| at);
        let apart = |m: usize| members().any(|o| held[o].tree != held[m].tree);
        let topped = |m: usize| members().any(|o| sure(o) && better(o, m));
        let mut next = Vec::new();
        for &before in &taken {
            let beats = |m: usize| before.is_some_and(|b| better(b, m));
            if members().all(|m| !sure(m) || beats(m)) {
                next.push(before);
            }
            next.extend(
                members()
                    .filter(|&m| apart(m) || !(topped(m) || beats(m)))
                    .map(Some),
            );
        }
        next.sort_unstable();
        next.dedup();
        taken = next;
    }
    taken
}

/// Adds to `keys` the keys of `id` that `weak_keys` gives for the ids that find it.
pub(crate) fn kind_keys(id: &ParsedSeqId, keys: &mut impl Extend<u64>) {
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

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1286-1328, 1581-1628
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:147-151
/// The keys of a text Seq-id with an accession for NCBI's reverse match
/// (`GetReverseMatchingHandles`, by which `CScope::GetSynonyms` binds ids to a Bioseq): the first
/// of an id `held` is one of the two of an id `id` exactly where `FindReverseMatch` of `id` gives
/// `held`: the accession (in any letter case) in the one handle tree of `id`, with the version of
/// `id` or none, whatever the names. No name finds one (`x_FindRevMatchByName` is empty), nor
/// another tree: of the weak match ([`weak_keys`]) turned round, these are a part.
pub(crate) fn reverse_match_keys(id: &ParsedSeqId) -> Option<[u64; 2]> {
    let text = id.textseq()?;
    let mut buf = [0; KEY_PART];
    let accession = part_hasher(b"reverse", &upper_part(text.accession.as_ref()?, &mut buf));
    let key = |version: Option<i32>| part_key(&accession, (handle_tree(id), version));
    Some([key(text.version), key(None)])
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

/// Of these, that of an accession without a version.
pub(crate) const MATCH_FORM_VERSIONLESS: u8 = 0b01;

/// The forms of `match_form` of a PDB Seq-id.
pub(crate) const MATCH_FORMS_PDB: u8 = 0b11_1100;

/// What [`ScopeIndex`] finds for an id: one Bioseq (its number), or several, alike (NCBI takes
/// the better weak match, `IsBetter`, else the later handle, or throws its conflict of TSEs:
/// `blast_formatter`'s loaded database sequences and `-subject` Bioseqs take NCBI's choice among
/// weak matches, [`weak_match_choice`], `QueryLookups::loaded_sequence` and `subject_finds`, as
/// the query Bioseqs added one by one do, [`ScopeIndex::finds_added`]; the other callers refuse
/// them).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Finds {
    One(usize),
    Several,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1253-1290
/// The Bioseqs of one data source of NCBI's scope (an archive's queries, its `-subject` Bioseqs)
/// by the keys of their ids, for the lookups of `CDataSource_ScopeInfo::x_GetSeqMatch`
/// ([`ScopeIndex::finds`]): `defline_set::scope_keys` of each id (the Bioseqs that hold the id
/// itself: a text Seq-id's accession with its version, so `gb|X.1|` is not `gb|X|`) and
/// `kind_keys` of each id (the Bioseqs that an id matches weakly, `weak_keys`). Each key holds the
/// first Bioseq with it and whether another has it too ([`Held`]): a lookup tells only one Bioseq
/// from several ([`Finds`]), and a query scope's reader asks the first (`first_holder`). One key
/// store of a scope (review 2 of line XT item X7-2a-1, S1): a query scope's reader asks it whether
/// an earlier record has a key ([`ScopeIndex::first_holder`]) instead of a set of its own.
///
/// The own and the weak keys share the store: their hash inputs differ from the first word on
/// (`scope_keys` hashes a slice of 2 to 4 parts; `part_key` a label of 9 or 12 letters first), so
/// an own key finds only own keys and a weak key only weak ones, as exactly as the 64-bit keys
/// tell ids apart at all (fix 4 of line XT item X7-2a-1: one table a scope instead of two). Each
/// key is in one of two parts: those added since the store was last settled (`open`, which a
/// reader asks while it adds a batch), and those before, sorted with what each holds in `width`
/// bytes (`sorted`, `held`), which take ~10 bytes a key where a hash table takes 17-39 (review 2
/// of line XT item X7-2a-1, S1: a scope of 100,000 `-parse_deflines` queries kept 6.8 MB more than
/// a set of the keys alone).
#[derive(Clone, Debug, Default)]
pub(crate) struct ScopeIndex {
    open: FxHashMap<u64, Held>,
    sorted: Box<[u64]>,
    held: Box<[u8]>,
    width: u8,
    /// Bit 0: a Bioseq with a name and no accession was added; bit 1: with a name and an
    /// accession (`name_kind_bit`).
    name_kinds: u8,
    /// The handle trees (bit `1 << tree`) of the Bioseqs added with a name and nothing else
    /// (`only_name_tree`): the only trees whose name-alone keys find one here (`weak_keys_in`).
    only_name_trees: u32,
    /// Whether two Bioseqs added here share a weak key ([`Self::shares_kinds`]).
    shares_kinds: bool,
}

/// What [`ScopeIndex`] holds for a key: the number of the first Bioseq with it, shifted left by
/// one, and in the low bit whether another Bioseq has it too.
type Held = u64;

/// The [`Held`] of a key that the Bioseq `item` has, alone so far.
fn held_by(item: usize) -> Held {
    (item as Held) << 1
}

/// What the [`Held`]s `held` of an id's keys find ([`ScopeIndex::found`]): the one Bioseq that
/// every key that holds one holds, or several (a key of several, or two keys of two).
fn found_in(held: impl IntoIterator<Item = Held>) -> Option<Finds> {
    let mut found = None;
    for held in held {
        let item = (held >> 1) as usize;
        match found {
            _ if held & 1 == 1 => return Some(Finds::Several),
            Some(first) if first != item => return Some(Finds::Several),
            _ => found = Some(item),
        }
    }
    found.map(Finds::One)
}

/// The own keys of an id (`defline_set::scope_keys`: at most one key, room for two), made once
/// for each lookup and add of the id that a caller asks ([`ScopeIndex::finds_itself`],
/// [`ScopeIndex::finds_first_added_own`], [`ScopeIndex::add_keys`]).
#[derive(Clone, Copy, Default)]
pub(crate) struct OwnKeys {
    keys: [u64; 2],
    len: u8,
}

impl OwnKeys {
    /// The own keys of `id`.
    pub(crate) fn of(id: &ParsedSeqId) -> Self {
        let mut own = OwnKeys::default();
        scope_keys_with(id, |key| {
            own.keys[usize::from(own.len)] = key;
            own.len += 1;
        });
        own
    }

    /// The keys, in their order.
    pub(crate) fn keys(&self) -> &[u64] {
        &self.keys[..usize::from(self.len)]
    }
}

/// What a [`ScopeIndex`] holds of the own keys of an id ([`OwnKeys`]), in the keys' order
/// ([`ScopeIndex::own_held`]): read by `first_holding`, `finds` and `finds_first_added` without a
/// key made or looked up twice.
#[derive(Clone, Copy)]
struct OwnHeld {
    held: [Held; 2],
    len: usize,
}

impl OwnHeld {
    fn held(&self) -> &[Held] {
        &self.held[..self.len]
    }

    /// The first Bioseq that holds an own key ([`ScopeIndex::first_holding`]).
    fn first(&self) -> Option<usize> {
        self.held().iter().map(|&held| (held >> 1) as usize).min()
    }

    /// What the own keys find ([`ScopeIndex::found`] of the keys).
    fn found(&self) -> Option<Finds> {
        found_in(self.held().iter().copied())
    }
}

impl ScopeIndex {
    /// What the key `key` holds, if any Bioseq has it.
    fn get(&self, key: u64) -> Option<Held> {
        match self.sorted.binary_search(&key) {
            Ok(at) => Some(self.held_at(at)),
            Err(_) => self.open.get(&key).copied(),
        }
    }

    fn held_at(&self, at: usize) -> Held {
        let width = usize::from(self.width);
        let mut bytes = [0; 8];
        bytes[..width].copy_from_slice(&self.held[at * width..][..width]);
        Held::from_le_bytes(bytes)
    }

    /// Notes `held` (another index's, or [`held_by`] of a Bioseq not below one added before) for
    /// `key`: a key that another first Bioseq has, or another index's several, holds several.
    /// What the key held before, if any Bioseq had it.
    fn insert(&mut self, key: u64, held: Held) -> Option<Held> {
        let joined = |before: Held| {
            if before >> 1 != held >> 1 || held & 1 == 1 {
                before | 1
            } else {
                before
            }
        };
        if let Ok(at) = self.sorted.binary_search(&key) {
            // The low bit of a held number that fits the width fits it too.
            let width = usize::from(self.width);
            let before = self.held_at(at);
            let joined = joined(before).to_le_bytes();
            self.held[at * width..][..width].copy_from_slice(&joined[..width]);
            return Some(before);
        }
        match self.open.entry(key) {
            std::collections::hash_map::Entry::Occupied(mut entry) => {
                let before = *entry.get();
                *entry.get_mut() = joined(before);
                Some(before)
            }
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(held);
                None
            }
        }
    }

    /// Every key with what it holds.
    fn entries(&self) -> impl Iterator<Item = (u64, Held)> + '_ {
        (0..self.sorted.len())
            .map(|at| (self.sorted[at], self.held_at(at)))
            .chain(self.open.iter().map(|(&key, &held)| (key, held)))
    }

    /// Moves the open keys into the sorted part where they are at least an eighth of it (always
    /// where it is empty), so that a scope that takes a batch after another rewrites its sorted
    /// part a bounded number of times per doubling. A store settles where it is kept after its
    /// adds ([`QueryIndex::of_shown`]) or takes more Bioseqs after a lookup: a scope of the run
    /// (`query_batch::QueryScopeSpan::Run`, and `query_batch::BatchCount`'s), whose last batch
    /// may leave open fewer keys than an eighth of the sorted ones. A scope of one batch does not
    /// settle: once its batch is added it keeps only its keys ([`QueryIndex::finish`], also where
    /// `BatchCount` made it).
    pub(crate) fn settle(&mut self) {
        if self.open.is_empty() || self.open.len() * 8 < self.sorted.len() {
            return;
        }
        let mut added: Vec<(u64, Held)> = std::mem::take(&mut self.open).into_iter().collect();
        added.sort_unstable_by_key(|&(key, _)| key);
        let most = added.iter().map(|&(_, held)| held).max().unwrap_or(0);
        let width_u8 = self.width.max(
            u8::try_from((Held::BITS - most.leading_zeros()).div_ceil(8).max(1))
                .expect("a u64 byte width fits in u8"),
        );
        let width = usize::from(width_u8);
        let len = self.sorted.len() + added.len();
        let (mut sorted, mut held) = (Vec::with_capacity(len), Vec::with_capacity(len * width));
        let mut put = |key: u64, value: Held| {
            sorted.push(key);
            held.extend_from_slice(&value.to_le_bytes()[..width]);
        };
        let mut before = 0;
        for (key, value) in added {
            while before < self.sorted.len() && self.sorted[before] < key {
                put(self.sorted[before], self.held_at(before));
                before += 1;
            }
            put(key, value);
        }
        for at in before..self.sorted.len() {
            put(self.sorted[at], self.held_at(at));
        }
        self.sorted = sorted.into_boxed_slice();
        self.held = held.into_boxed_slice();
        self.width = width_u8;
    }

    /// The bytes that the keys take apart from the struct (a hash table's bucket: a key, a held
    /// number and a control byte).
    #[cfg(test)]
    fn bytes(&self) -> usize {
        self.open.capacity() * (8 + 8 + 1) + self.sorted.len() * 8 + self.held.len()
    }

    /// The number of keys.
    #[cfg(test)]
    fn len(&self) -> usize {
        self.sorted.len() + self.open.len()
    }

    /// The keys alone, sorted, in one block of their size ([`QueryIndex::finish`]).
    fn into_keys(self) -> Box<[u64]> {
        let mut keys = Vec::with_capacity(self.sorted.len() + self.open.len());
        keys.extend_from_slice(&self.sorted);
        keys.extend(self.open.into_keys());
        keys.sort_unstable();
        keys.into_boxed_slice()
    }

    /// What the keys `keys` find: the one Bioseq that every key that holds one holds, or several
    /// (a key of several, or two keys of two).
    fn found(&self, keys: &[u64]) -> Option<Finds> {
        found_in(keys.iter().filter_map(|&key| self.get(key)))
    }

    /// What the data source holds of the own keys `own` of an id, each key looked up once.
    fn own_held(&self, own: &OwnKeys) -> OwnHeld {
        let mut held = OwnHeld {
            held: [0; 2],
            len: 0,
        };
        for &key in own.keys() {
            if let Some(each) = self.get(key) {
                held.held[held.len] = each;
                held.len += 1;
            }
        }
        held
    }

    /// Adds the Bioseq `item` (not below a Bioseq added before) with the id `id`.
    pub(crate) fn add(&mut self, item: usize, id: &ParsedSeqId) {
        self.add_keys(item, OwnKeys::of(id).keys(), id);
    }

    /// `add` of an id whose own keys (`defline_set::scope_keys`) the caller made: `own`. The
    /// first Bioseq before `item` that held an own key of the id, if any (the least, as
    /// [`ScopeIndex::first_holding`]), which the insert reads at no lookup of its own
    /// ([`QueryHandles::add`]).
    pub(crate) fn add_keys(&mut self, item: usize, own: &[u64], id: &ParsedSeqId) -> Option<usize> {
        let held = held_by(item);
        let mut earlier: Option<usize> = None;
        for &key in own {
            if let Some(before) = self.insert(key, held) {
                let first = (before >> 1) as usize;
                if first != item {
                    earlier = Some(earlier.map_or(first, |earlier| earlier.min(first)));
                }
            }
        }
        let name_kind = name_kind_bit(id);
        self.name_kinds |= name_kind;
        if name_kind & 1 != 0 {
            if let Some(tree) = only_name_tree(id) {
                self.only_name_trees |= 1 << tree;
            }
        }
        for_each_kind_key(id, |key| {
            let before = self.insert(key, held);
            self.shares_kinds |= before.is_some_and(|before| (before >> 1) as usize != item);
        });
        earlier
    }

    /// Whether a Bioseq has the key `key`, own or weak (`defline_set::scope_keys`,
    /// `id_scope::kind_keys`: apart by their tags). A query scope's reader asks the first holder
    /// (`first_holder`), of the records before a part of the run's scope alone
    /// (`query_batch::QueryScope`).
    #[cfg(test)]
    pub(crate) fn holds(&self, key: u64) -> bool {
        self.get(key).is_some()
    }

    /// The handle trees (bit `1 << tree`) of the Bioseqs added with a name and nothing else: the
    /// only ids that a `pir` or `prf` accession alone can find by its name (`weak_keys_with`),
    /// so the only trees whose unpacked accessions can block a lookup here
    /// (`mask_handle::UnpackedAccessions::in_trees`); 0 where none is.
    pub(crate) fn only_name_trees(&self) -> u32 {
        self.only_name_trees
    }

    /// Whether two of the Bioseqs that [`Self::add_keys`] added share a weak key: the accession,
    /// both with a version or both without one, or a name.
    pub(crate) fn shares_kinds(&self) -> bool {
        self.shares_kinds
    }

    /// Whether a Bioseq in the scope has the same name as `id` with the opposite accession
    /// presence (`!accession`), whatever its release ([`holds_other_name_kind`]).
    #[cfg(test)]
    pub(crate) fn holds_other_name_kind(&self, id: &ParsedSeqId) -> bool {
        holds_other_name_kind(self.name_kinds, id, |key| self.holds(key))
    }

    /// The first Bioseq with the own key `key` (`defline_set::scope_keys`), by which NCBI's reader
    /// counts a later record with that id (`query_batch::Meets::Repeat`). A weak key
    /// (`kind_keys`), in the same store, gives its first Bioseq too: `holds_before` asks with
    /// those as well.
    pub(crate) fn first_holder(&self, key: u64) -> Option<usize> {
        self.get(key).map(|held| (held >> 1) as usize)
    }

    /// Whether a Bioseq numbered below `end` has one of the keys `keys`: a key holds its first
    /// Bioseq ([`Held`]), so one that a later Bioseq has too answers as in a store that ends there.
    fn holds_before(&self, keys: &[u64], end: usize) -> bool {
        keys.iter()
            .any(|&key| self.first_holder(key).is_some_and(|item| item < end))
    }

    /// The first Bioseq that holds `id` itself (an own key, `defline_set::scope_keys`): the least
    /// of its own keys' first Bioseqs, as `blast_formatter`'s record of the loaded database
    /// sequences takes the first load of an id that one resolved (`x_IsBetter`).
    pub(crate) fn first_holding(&self, id: &ParsedSeqId) -> Option<usize> {
        self.own_held(&OwnKeys::of(id)).first()
    }

    /// What NCBI's scope finds for `id` in this data source: a Bioseq with an id that the scope
    /// takes for `id` itself (`x_FindBestTSE`), else one with an id that `id` matches weakly
    /// (`GetMatchingHandles` with `eAllowWeakMatch`: an accession without a version finds every
    /// version of it, one with a version only that version, `x_FindMatchByAcc`), or several.
    pub(crate) fn finds(&self, id: &ParsedSeqId) -> Option<Finds> {
        self.finds_with(id, NameBlockers::Unknown)
    }

    /// `finds` of a lookup whose handles' unpacked accessions are `blockers` (`weak_keys_with`):
    /// the Bioseq or Bioseqs of the id itself ([`ScopeIndex::finds_itself`]), else those that it
    /// matches weakly ([`ScopeIndex::found_weakly`]).
    pub(crate) fn finds_with(&self, id: &ParsedSeqId, blockers: NameBlockers<'_>) -> Option<Finds> {
        self.finds_itself(&OwnKeys::of(id))
            .or_else(|| self.found_weakly(id, blockers))
    }

    /// What the own keys `own` of an id find ([`OwnKeys::of`]): the Bioseq or Bioseqs that hold
    /// the id itself, which `finds` takes before any weak match (`None`: `finds` is
    /// [`ScopeIndex::found_weakly`]), each key looked up once. `first_holding` is `Some` exactly
    /// where this is.
    pub(crate) fn finds_itself(&self, own: &OwnKeys) -> Option<Finds> {
        self.own_held(own).found()
    }

    /// What the ids that `id` matches weakly find (`weak_keys_with`, of a lookup whose handles'
    /// unpacked accessions are `blockers`): `finds_with` where no own key of `id` finds a Bioseq
    /// ([`ScopeIndex::finds_itself`] is `None`). The weak keys are made only here.
    pub(crate) fn found_weakly(
        &self,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        let mut weak = Vec::new();
        weak_keys_in(id, blockers, self.only_name_trees, &mut weak);
        self.found(&weak)
    }

    /// [`ScopeIndex::finds_first_added_own`] with the own keys of `id` made here.
    #[cfg(test)]
    pub(crate) fn finds_first_added(
        &self,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        self.finds_first_added_own(&OwnKeys::of(id), id, blockers)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:240-247, 1390-1468, 2642-2664
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1114, 1141-1153
    /// `finds` of `id`, whose own keys the caller made (`own`, [`OwnKeys::of`] of `id`), in a data
    /// source of Bioseqs added one by one (`CScope::AddBioseq`: the request's query Bioseqs), as
    /// far as the keys tell it. Each added Bioseq is a static TSE whose blob version is below the
    /// one before (`AddStaticTSE`), so of the Bioseqs that hold an id's own handle `x_FindBestTSE`
    /// keeps the first added (`GetBestTSEs`, `IsBetter`), with no conflict. The own key of an id is
    /// its handle (`defline_set::scope_keys`) but for an id whose key also holds the ids of other
    /// handles: a text id with an accession (the accession with its version: with a name or
    /// without, another release, `gb|` and `emb|` of an accession that does not pack), a local or
    /// general tag of a number (`id 123` and `str "123"`) and a patent (its `number` and its
    /// `app-number`). There one Bioseq of the key, with no other that a text id's weak keys find,
    /// is the one NCBI finds by the handle or weakly, but for a patent, a general tag below 0 or a
    /// tag string of a number outside int, whose forms NCBI does not link (`other_form`); `Several`
    /// there and where the keys hold more, which [`AddedHandles::finds`] tells apart by the
    /// Bioseqs' ids (the one that holds the id's own handle, or none).
    /// The weak finds take the trees that `blockers`, the handles' unpacked accessions at the
    /// lookup, leave open (`weak_keys_with`).
    fn finds_first_added_own(
        &self,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        // The id's own keys, looked up once: their first Bioseq (`first_holding`) and what they
        // find (`finds`).
        let own = self.own_held(own);
        // Where no Bioseq holds the id's own key: what it matches weakly (`finds`).
        let Some(first) = own.first() else {
            return self.found_weakly(id, blockers);
        };
        if !own_key_merges(id) {
            return Some(Finds::One(first));
        }
        // `finds` by the own key: `Several` where the key holds more than `first`.
        match own.found() {
            Some(Finds::One(_)) if id.textseq().is_none() => {
                // One Bioseq of the key is the one NCBI finds only where `FindMatch` links the
                // two forms (a local tag, a general tag of a number not below 0, each within
                // int); else (a patent, a general tag below 0, a tag string of a number outside
                // int) only one that holds the id's own handle is found.
                Some(match other_form(id) {
                    Some(_) => Finds::One(first),
                    None => Finds::Several,
                })
            }
            Some(Finds::One(_)) => Some(match self.found_weakly(id, blockers) {
                None => Finds::One(first),
                Some(Finds::One(other)) if other == first => Finds::One(first),
                Some(_) => Finds::Several,
            }),
            found => found,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
    /// What NCBI's scope finds for `id` (its own keys `own`, [`OwnKeys::of`] of `id`) among the
    /// Bioseqs of this data source, added one by one in the order of their numbers
    /// (`CScope::AddBioseq`: the request's query Bioseqs), as `x_GetSeqMatch` finds it: the first
    /// added of those that hold `id`'s own handle, else of the handles that `id` matches weakly the
    /// first added of the one that NCBI's walk takes ([`ScopeIndex::finds_first_added_own`], and
    /// where its keys find several, [`AddedHandles::finds`], [`weak_match_choice`]); `Several`
    /// where the walk ends at two Bioseqs (NCBI's choice follows the addresses of their records).
    /// The one owner of that rule for the lookups made after the Bioseqs are added (the query
    /// reader asks while it adds them, of its own store [`QueryHandles`]):
    /// `blast_formatter`'s query Bioseqs (`ScopeBioseqs::queries_holding`) and the search's queries
    /// of a scope (`report::query_bioseq`'s span holders and the held reports' numbered scope,
    /// through [`QueryIndex::first_added`]): `blockers` are the unpacked accessions of the
    /// lookup's handles, whose trees the weak finds leave closed ([`NameBlockers`]: `Known` at the
    /// lookup's moment for `blast_formatter`, `Unknown` for the search programs); `handles` keeps
    /// the [`AddedHandles`] of the Bioseqs, made by the first lookup whose keys find several of
    /// them from `added` (each Bioseq's ids with its number, in the order added), the same for
    /// every moment; `ids_of` gives the ids of a Bioseq.
    pub(crate) fn finds_added<'i, 'j, A, I>(
        &self,
        (own, id): (&OwnKeys, &ParsedSeqId),
        blockers: NameBlockers<'_>,
        handles: &OnceCell<AddedHandles>,
        added: impl FnOnce() -> A,
        ids_of: impl Fn(usize) -> I,
    ) -> Option<Finds>
    where
        A: IntoIterator<Item = (usize, &'i ParsedSeqId)>,
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        match self.finds_first_added_own(own, id, blockers) {
            Some(Finds::Several) => handles
                .get_or_init(|| AddedHandles::new(added(), &ids_of))
                .finds(id, blockers, ids_of),
            found => found,
        }
    }

    /// `finds` of an id whose own keys (`defline_set::scope_keys`) are `own` and the keys of the
    /// ids that it matches weakly (`weak_keys`) are `weak`, made once by the caller
    /// ([`ReportedKeys`]): what is found, and whether it is found weakly (no own key finds one).
    pub(crate) fn finds_keys(&self, own: &[u64], weak: &[u64]) -> (Option<Finds>, bool) {
        if let Some(found) = self.found(own) {
            return (Some(found), false);
        }
        (self.found(weak), true)
    }

    /// Adds the Bioseqs of `other`, each numbered `offset` after its number there (`offset` not
    /// below a Bioseq of this data source).
    fn extend(&mut self, other: &ScopeIndex, offset: usize) {
        self.name_kinds |= other.name_kinds;
        self.only_name_trees |= other.only_name_trees;
        for (key, held) in other.entries() {
            self.insert(key, held + held_by(offset));
        }
    }
}

/// Whether the own key of `id` (`defline_set::scope_keys`) also holds the ids of other handles
/// than its own (`CSeq_id_Handle`, [`exact_handle_key`]): a text id with an accession (the
/// accession with its version: with a name or without, another name or release, another
/// alternative), a local or general tag of a number (`id 123` and `str "123"`; `str "0123"` is a
/// string of its own key, `object_id_number`) and a patent (its `number` and its `app-number`).
/// The one owner of that rule: the finds of
/// [`ScopeIndex::finds_first_added_own`] and the reader's handles ([`query_handle_into`]) ask it.
pub(crate) fn own_key_merges(id: &ParsedSeqId) -> bool {
    match id {
        ParsedSeqId::Local(tag) | ParsedSeqId::General(Dbtag { tag, .. }) => {
            object_id_number(tag).is_some()
        }
        ParsedSeqId::Patent(_) => true,
        _ => id.textseq().is_some_and(|text| text.accession.is_some()),
    }
}

/// The key of the `CSeq_id_Handle` of `id` (`mask_handle_key`, `hash_handle_bytes`: the own
/// hash of [`mapper_handle_hashes`]); `None` for an id without one (a text id with neither
/// accession nor name, a `giim` id).
fn exact_handle_key(id: &ParsedSeqId) -> Option<u64> {
    with_handle_key(id, hash_handle_bytes)
}

/// The first of a record's ids `ids` whose handle ([`exact_handle_key`]) an id before it has.
pub(crate) fn doubled_id(ids: &[ParsedSeqId]) -> Option<&ParsedSeqId> {
    let same = |held: &ParsedSeqId, id: &ParsedSeqId| {
        handle_tree(held) == handle_tree(id)
            && exact_handle_key(id).is_some_and(|key| exact_handle_key(held) == Some(key))
    };
    (ids.iter().enumerate())
        .find(|&(at, id)| ids[..at].iter().any(|held| same(held, id)))
        .map(|(_, id)| id)
}

/// The handle of the id `id` by which a query scope's reader tells the records of one own key
/// apart ([`QueryHandles`]), written to the end of `form`: its compact form
/// (`mask_handle::compact_handle_key_into`: two ids' forms are equal exactly where their
/// `CSeq_id_Handle`s are) where the own key of `id` also holds other handles ([`own_key_merges`];
/// every such id has one); else nothing, and `false`, the own key being its handle. The one maker
/// of the handles that `QueryHandles` keeps and is asked with; a record's are made once, by its
/// one reader (`query_batch::BatchCount`, which counts it and adds it to its scope for the scopes
/// of the queries too: `query_batch::CountedBatch`), into [`RecordHandles`].
pub(crate) fn query_handle_into(id: &ParsedSeqId, form: &mut Vec<u8>) -> bool {
    if !own_key_merges(id) {
        return false;
    }
    let start = form.len();
    let made = matches!(compact_handle_key_into(id, form), Ok(true));
    if !made {
        form.truncate(start);
    }
    made
}

/// The handles of the ids of one record ([`query_handle_into`] of each, in the order of the ids)
/// in one buffer: its reader's, made once a record and kept for the next record's.
#[derive(Clone, Debug, Default)]
pub(crate) struct RecordHandles {
    forms: Vec<u8>,
    /// By id, where its handle lies in `forms`; `None` for an id whose own key is its handle.
    spans: Vec<Option<(usize, usize)>>,
}

impl RecordHandles {
    /// The handles of the ids `ids`.
    #[cfg(test)]
    pub(crate) fn of(ids: &[ParsedSeqId]) -> Self {
        let mut handles = Self::default();
        handles.make(ids);
        handles
    }

    /// Makes the handles of the ids `ids` in place of those before.
    pub(crate) fn make(&mut self, ids: &[ParsedSeqId]) {
        self.forms.clear();
        self.spans.clear();
        for id in ids {
            let start = self.forms.len();
            let made = query_handle_into(id, &mut self.forms);
            self.spans.push(made.then_some((start, self.forms.len())));
        }
    }

    /// The handle of the id at `at` of the ids (`None`: its own key is its handle).
    pub(crate) fn get(&self, at: usize) -> Option<&[u8]> {
        self.spans[at].map(|(start, end)| &self.forms[start..end])
    }

    /// The number of the ids.
    pub(crate) fn id_count(&self) -> usize {
        self.spans.len()
    }

    /// The handle of each id, in the order of the ids.
    pub(crate) fn each(&self) -> impl Iterator<Item = Option<&[u8]>> + '_ {
        (0..self.spans.len()).map(|at| self.get(at))
    }

    /// Takes each id for one whose own key is its handle: the reader then tells no two handles of one
    /// own key apart.
    pub(crate) fn read_by_own_keys(&mut self) {
        self.spans.fill(None);
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1845-1890, 1893-1909, 2038-2058
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:2696-2766
/// The handle that NCBI's `FindMatch` adds to the handle of a local or general id: the same
/// tag's other form, `id` of a number and `str` of its digits (a local tag's number as
/// `sx_ParseLocalStrId` reads it, a general tag's when it is not below 0,
/// `StringToNonNegativeInt` and `IntToString`): the general id's `db`, the number, and whether
/// the other form is the `str` (the tag is an `id`). `None` for another id: their trees match the
/// handle alone (patents: `number` and `app-number` are two handles that do not match).
fn other_form(id: &ParsedSeqId) -> Option<(Option<&[u8]>, i32, bool)> {
    let (db, tag) = match id {
        ParsedSeqId::Local(tag) => (None, tag),
        ParsedSeqId::General(dbtag) => (Some(dbtag.db.as_slice()), &dbtag.tag),
        _ => return None,
    };
    let number = i32::try_from(object_id_number(tag)?).ok()?;
    if db.is_some() && number < 0 {
        return None;
    }
    Some((db, number, matches!(tag, ObjectId::Id(_))))
}

/// The local or general id of [`other_form`].
pub(super) fn other_form_id(id: &ParsedSeqId) -> Option<ParsedSeqId> {
    let (db, number, to_str) = other_form(id)?;
    let tag = match to_str {
        true => ObjectId::Str(number.to_string().into_bytes()),
        false => ObjectId::Id(number),
    };
    Some(match db {
        Some(db) => ParsedSeqId::General(Dbtag {
            db: db.to_vec(),
            tag,
        }),
        None => ParsedSeqId::Local(tag),
    })
}

/// `f` of the `mask_handle_key` bytes of the handle of [`other_form`] (`None` where `id` has no
/// other form), its digits written on the stack.
pub(super) fn with_other_form_handle<R>(id: &ParsedSeqId, f: impl FnOnce(&[u8]) -> R) -> Option<R> {
    use std::io::Write as _;
    let (db, number, to_str) = other_form(id)?;
    // An i32 in decimal with its sign: at most 11 letters.
    let mut digits = [0u8; 11];
    let other = if to_str {
        let mut rest = &mut digits[..];
        write!(rest, "{number}").expect("an i32 in decimal fits in 11 letters");
        let len = 11 - rest.len();
        ObjectTagRef::Str(&digits[..len])
    } else {
        ObjectTagRef::Id(number)
    };
    Some(with_object_handle_key(id, db, other, f))
}

/// Whether the handle of `id` (`mask_handle_key`) is `handle`: the confirm of a handle key
/// (`hash_handle_bytes`, which two handles may share), and the test of each id of a database
/// sequence's header (`common::database::header_holds_handle`).
pub(crate) fn has_handle(id: &ParsedSeqId, handle: &[u8]) -> bool {
    with_handle_key(id, |own| own == handle) == Some(true)
}

/// The keys of the accession and the name of the text id `text` in upper case, one class each,
/// under which [`AddedHandles`] keeps the Bioseqs that an id of that accession or name can match
/// weakly (`x_FindMatchByAcc`, `x_FindMatchByName`; a `pir` or `prf` accession alone matches a
/// name of its text, `eOnlyName`, so the two share one class).
pub(super) fn class_keys(text: &TextseqId) -> impl Iterator<Item = u64> + '_ {
    let parts = [&text.accession, &text.name].into_iter().flatten();
    parts.map(|part| class_key(part))
}

/// The key of the accession or name `part` ([`class_keys`]).
pub(super) fn class_key(part: &[u8]) -> u64 {
    let mut hasher = DefaultHasher::new();
    hasher.write(b"weak class");
    hasher.write_usize(part.len());
    for &letter in part {
        hasher.write_u8(letter.to_ascii_uppercase());
    }
    hasher.finish()
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1390-1468
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:301-311
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:250-275, 1251-1296, 1436-1494, 1564-1572
/// The handles of the ids of Bioseqs added one by one (the request's query Bioseqs), by which
/// NCBI's scope finds the Bioseq of an id that [`ScopeIndex::finds_first_added_own`] finds
/// `Several` of (`x_GetSeqMatch`). The first Bioseq that holds the id's own handle
/// (`x_FindBestTSE`, the first added: `keys`); where none does, of the handles that the id
/// matches weakly (`GetMatchingHandles` with `eAllowWeakMatch`: for a text id
/// `weak_match_holds`, for a local or general tag its other form, `other_form`) the one that
/// NCBI's walk of its set of handles takes, with its first added Bioseq ([`weak_match_choice`],
/// the one owner of that choice: a handle better than every other ([`better_handle`]), else the
/// last of a set ordered by packed value, `gb|X.1|NAME` after `gb|X.1|` and `tpg|X.2|`).
/// `Several` where the walk ends at two Bioseqs, as where the order of two handles follows the
/// addresses of their records (two unpacked handles of one version or of two trees). Made once
/// for a scope, by the first lookup that needs it, so that an archive whose ids its keys tell
/// apart makes none.
///
/// `QueryHandles` is the query reader's store of the same rule of `x_GetSeqMatch`, that the first
/// added Bioseq that holds the handle is taken. It is a separate store because the reader asks
/// while it adds each record, which holds its own handle: it needs no weak walk, and it keeps the
/// handles it compares (their forms), where this store confirms a key by the records' ids, as
/// a reader that no longer holds an earlier batch's records cannot.
#[derive(Clone, Debug, Default)]
pub(crate) struct AddedHandles {
    /// The first Bioseq with each handle, each slot the handle's key and the Bioseq.
    keys: HandleKeys<(u64, usize)>,
    /// The Bioseqs with a text id of each accession or name (`class_keys`), in the order added.
    classes: FxHashMap<u64, Vec<usize>>,
}

/// Items under the keys of their `CSeq_id_Handle`s (`hash_handle_bytes` of the `mask_handle_key`
/// bytes), each found by its key and confirmed by the handle itself, as a key is only a hash of
/// the handle, which two handles may share: the one form in which [`AddedHandles`] (a Bioseq
/// whose ids hold the handle) and [`HandleSet`] (the handle's bytes) find a handle by its key.
/// An open-addressing table: a power of two of slots (none until an item is added), each an item
/// with its key's tag (`key_tag`, never 0) or empty (tag 0); an item is in the first empty slot
/// from its key's (the key's low bits, then the next slots: linear probing), and at most 7/8 of
/// the slots are full, so that a lookup ends at an empty slot and finds the items of one key in
/// the order added. A lookup reads only the items whose tag is its key's: an item of a key whose
/// tag differs is passed by its tag, without reading what the item names ([`HandleSet`]'s bytes).
/// A slot holds only what its owner needs to tell the item's key again when the table grows:
/// [`HandleSet`]'s holds the start of the handle's bytes, whose hash is the key; [`AddedHandles`]'s
/// holds the key beside the Bioseq (a Bioseq has a handle for each of its ids).
#[derive(Clone, Debug, Default)]
struct HandleKeys<S> {
    /// Each slot's tag: 0 where the slot is empty, else its item's key's (`key_tag`).
    tags: Vec<u8>,
    /// Each slot's item (in an empty slot, one that was there or `S::default()`, never read).
    slots: Vec<S>,
    /// The number of full slots.
    len: usize,
}

/// The tag of `key` in [`HandleKeys`]: its bits 25-31 folded with its top 7 bits (exclusive or),
/// with the 8th bit set so that no tag is 0 (an empty slot's). A key's slot is taken from its low
/// bits, so that the tag tells apart most keys whose items meet in one run of full slots. Bits
/// 25-31 are filled on every target: where `usize` has 32 bits (wasm32, the Web), FxHash
/// (`hash_handle_bytes`, whose state is a `usize`) gives keys below 2^32, whose top bits are 0; on a
/// 64-bit target they lie above the slot bits of every table below 2^25 slots, and the top bits
/// tell keys apart where a table has more.
fn key_tag(key: u64) -> u8 {
    ((key >> 57) ^ (key >> 25)) as u8 | 0x80
}

impl<S: Copy + Default> HandleKeys<S> {
    /// The first item of `key`, in the order added, for which `holds` is true. `holds` is asked of
    /// each item with the key's tag from the key's slot to the first empty one, items of other
    /// keys of the tag among them.
    fn holder(&self, key: u64, mut holds: impl FnMut(S) -> bool) -> Option<S> {
        let mask = self.tags.len().checked_sub(1)?;
        let tag = key_tag(key);
        let mut at = key as usize & mask;
        loop {
            match self.tags[at] {
                0 => return None,
                full if full == tag && holds(self.slots[at]) => return Some(self.slots[at]),
                _ => at = (at + 1) & mask,
            }
        }
    }

    /// Adds `item` under `key` (an item whose handle no item of the key holds,
    /// [`HandleKeys::holder`]); `key_of` tells the key of each item held where the table grows.
    fn add(&mut self, key: u64, item: S, key_of: impl FnMut(S) -> u64) {
        if self.len >= self.tags.len() - self.tags.len() / 8 {
            self.grow(key_of);
        }
        self.place(key, item);
        self.len += 1;
    }

    /// Writes `item` with `key`'s tag in the first empty slot from `key`'s.
    fn place(&mut self, key: u64, item: S) {
        let mask = self.tags.len() - 1;
        let mut at = key as usize & mask;
        while self.tags[at] != 0 {
            at = (at + 1) & mask;
        }
        self.tags[at] = key_tag(key);
        self.slots[at] = item;
    }

    /// Doubles the slots (8 at first) and moves each item to the first empty slot from its key's
    /// (`key_of`). The items are moved from an empty slot on, so that each run of full slots moves
    /// from its start and the items of one key stay in the order added.
    fn grow(&mut self, mut key_of: impl FnMut(S) -> u64) {
        let size = (self.tags.len() * 2).max(8);
        let tags = std::mem::replace(&mut self.tags, vec![0; size]);
        let slots = std::mem::replace(&mut self.slots, vec![S::default(); size]);
        let from = tags.iter().position(|&tag| tag == 0).unwrap_or(0);
        for at in (from..tags.len()).chain(0..from) {
            if tags[at] != 0 {
                self.place(key_of(slots[at]), slots[at]);
            }
        }
    }

    /// Empties the table, keeping its slots.
    fn clear(&mut self) {
        self.tags.fill(0);
        self.len = 0;
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:193-200
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:445-452
/// A set of `CSeq_id_Handle`s, two of them one where NCBI's are (`operator==`: the same packed
/// number and info, the same `mask_handle_key` bytes), as `CSAM_Headers::AddSequence` keeps the
/// handles of a run's `@SQ` lines (`report::sam`). Each handle's bytes are kept once, after their
/// length, in one buffer, found by the handle's key ([`HandleKeys`], whose slot is the start of the
/// handle in the buffer) and compared whole: two handles whose keys are equal are two handles
/// where their bytes differ. Nothing is allocated until a handle is added. The set keeps the bytes
/// because a search holds no other copy: the references of SAM's default mode are queries, which a
/// search drops batch by batch, and an `@SQ` line's name does not tell its handle
/// (`gb|AF000001.1|`, `gb|AF000001.1|NAME` and `lcl|AF000001.1` are three handles named
/// `AF000001.1`).
#[derive(Debug, Default)]
pub(crate) struct HandleSet {
    /// The handles by their keys, each slot the start of a handle in `bytes`.
    keys: HandleKeys<usize>,
    /// Each handle's length (LEB128) and bytes, in the order added.
    bytes: Vec<u8>,
}

impl HandleSet {
    /// Adds the handle of `id`: `Some(true)` where the set did not hold it, `Some(false)` where it
    /// did, `None` where `id` has no handle of its own to keep (`with_handle_key`: a text id with
    /// neither accession nor name, whose every `GetHandle` is a new handle; a `giim` id, whose
    /// handle depends on the giim ids looked up before it).
    pub(crate) fn insert(&mut self, id: &ParsedSeqId) -> Option<bool> {
        with_handle_key(id, |handle| self.insert_handle(handle, hash_handle_bytes))
    }

    /// Adds the handle whose `mask_handle_key` bytes are `handle`, the key of each handle `key_of`
    /// of its bytes (`hash_handle_bytes`; a test's own, to give handles one key); whether the set
    /// did not hold it.
    fn insert_handle(&mut self, handle: &[u8], key_of: impl Fn(&[u8]) -> u64) -> bool {
        let key = key_of(handle);
        let bytes = &self.bytes;
        if self
            .keys
            .holder(key, |start| stored_handle(bytes, start) == handle)
            .is_some()
        {
            return false;
        }
        let start = self.bytes.len();
        let mut len = handle.len();
        while len >= 0x80 {
            self.bytes.push((len & 0x7f) as u8 | 0x80);
            len >>= 7;
        }
        self.bytes.push(len as u8);
        self.bytes.extend_from_slice(handle);
        let bytes = &self.bytes;
        self.keys
            .add(key, start, |start| key_of(stored_handle(bytes, start)));
        true
    }

    /// Empties the set, keeping what it allocated.
    pub(crate) fn clear(&mut self) {
        self.keys.clear();
        self.bytes.clear();
    }

    /// The bytes that the set holds (its slots and handles), for the tests of what a run
    /// allocates.
    #[cfg(test)]
    pub(crate) fn capacity(&self) -> usize {
        self.keys.tags.capacity()
            + self.keys.slots.capacity() * std::mem::size_of::<usize>()
            + self.bytes.capacity()
    }
}

/// The bytes of the handle that [`HandleSet::insert_handle`] wrote at `start` of `bytes`.
fn stored_handle(bytes: &[u8], start: usize) -> &[u8] {
    let (mut len, mut shift, mut at) = (0usize, 0, start);
    loop {
        let byte = bytes[at];
        at += 1;
        len |= usize::from(byte & 0x7f) << shift;
        if byte < 0x80 {
            break;
        }
        shift += 7;
    }
    &bytes[at..at + len]
}

/// A handle that an id matches weakly ([`AddedHandles::finds`]).
struct WeakHandle<'i> {
    /// The handle's key (`hash_handle_bytes`).
    key: u64,
    /// The id of the first Bioseq with the handle that showed it.
    id: &'i ParsedSeqId,
    /// Its first Bioseq.
    item: usize,
    /// Whether the weak match surely takes it (`weak_match_with`): `false` where NCBI's set of
    /// matching handles may or may not hold it (a `pir` or `prf` name, `NameBlockers::Unknown`).
    sure: bool,
}

impl AddedHandles {
    /// The handles of the ids `added` (each with its Bioseq, in the order the Bioseqs were added);
    /// `ids_of` gives the ids of a Bioseq.
    fn new<'i, 'j, I>(
        added: impl IntoIterator<Item = (usize, &'i ParsedSeqId)>,
        ids_of: impl Fn(usize) -> I,
    ) -> Self
    where
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        let mut handles = Self::default();
        handles.extend(added, ids_of);
        handles
    }

    /// Adds the handles of the ids `added` (as [`AddedHandles::new`] takes them), of Bioseqs after
    /// those added before.
    pub(crate) fn extend<'i, 'j, I>(
        &mut self,
        added: impl IntoIterator<Item = (usize, &'i ParsedSeqId)>,
        ids_of: impl Fn(usize) -> I,
    ) where
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        for (item, id) in added {
            with_handle_key(id, |handle| {
                self.add_handle(hash_handle_bytes(handle), item, handle, &ids_of);
            });
            let Some(text) = id.textseq() else {
                continue;
            };
            for key in class_keys(text) {
                let items = self.classes.entry(key).or_default();
                if items.last() != Some(&item) {
                    items.push(item);
                }
            }
        }
    }

    /// Adds the Bioseq `item` (not below a Bioseq added before) with the handle `handle` (its
    /// `mask_handle_key` bytes) under the key `key` (`HandleKeys::add`): where neither `item` nor a
    /// Bioseq whose ids hold the handle is under the key (the key is new, or another handle has it).
    fn add_handle<'j, I>(
        &mut self,
        key: u64,
        item: usize,
        handle: &[u8],
        ids_of: &impl Fn(usize) -> I,
    ) where
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        let taken = self.keys.holder(key, |(other, at)| {
            other == key
                && (at == item || ids_of(at).into_iter().any(|held| has_handle(held, handle)))
        });
        if taken.is_none() {
            self.keys.add(key, (key, item), |(other, _)| other);
        }
    }

    /// The first Bioseq with the handle `handle` (its `mask_handle_key` bytes) of the key `key`:
    /// of the Bioseqs under the key (`HandleKeys::holder`) the first whose ids (`ids_of`) hold the
    /// handle itself, as a key is only the handle's hash.
    fn holder<'j, I>(&self, key: u64, handle: &[u8], ids_of: &impl Fn(usize) -> I) -> Option<usize>
    where
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        self.keys
            .holder(key, |(other, item)| {
                other == key
                    && ids_of(item)
                        .into_iter()
                        .any(|held| has_handle(held, handle))
            })
            .map(|(_, item)| item)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
    /// The Bioseq that NCBI's scope finds for the id `id`, where the keys find several (`None`
    /// where it finds none) of a lookup whose handles' unpacked accessions are `blockers`
    /// (`weak_match_with`; `Several` where NCBI's walk of the handles ends at two Bioseqs, or a
    /// handle that may match, a `pir` or `prf` name under `NameBlockers::Unknown`, decides the
    /// choice); `ids_of` gives the ids of a Bioseq.
    fn finds<'i, I>(
        &self,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
        ids_of: impl Fn(usize) -> I,
    ) -> Option<Finds>
    where
        I: IntoIterator<Item = &'i ParsedSeqId>,
    {
        let holder = |handle: &[u8]| self.holder(hash_handle_bytes(handle), handle, &ids_of);
        if let Some(item) = with_handle_key(id, holder).flatten() {
            return Some(Finds::One(item));
        }
        let Some(text) = id.textseq() else {
            return with_other_form_handle(id, holder)?.map(Finds::One);
        };
        let mut items: Vec<usize> = class_keys(text)
            .filter_map(|key| self.classes.get(&key))
            .flatten()
            .copied()
            .collect();
        items.sort_unstable();
        items.dedup();
        // Each handle that `id` matches weakly, surely or maybe, once (a key confirmed by the
        // handle's bytes).
        let mut handles: Vec<WeakHandle<'i>> = Vec::new();
        for item in items {
            for held in ids_of(item) {
                let matched = weak_match_with(id, held, blockers);
                if matched == Some(false) {
                    continue;
                }
                let Some((key, seen)) = with_handle_key(held, |handle| {
                    let key = hash_handle_bytes(handle);
                    let seen = handles
                        .iter()
                        .any(|other| other.key == key && has_handle(other.id, handle));
                    (key, seen)
                }) else {
                    continue;
                };
                if !seen {
                    handles.push(WeakHandle {
                        key,
                        id: held,
                        item,
                        sure: matched.is_some(),
                    });
                }
            }
        }
        // NCBI's walk of its set of these handles ([`weak_match_choice_of`]): a handle that may
        // match (`sure` false) is walked where the set holds it, and the choice is left open
        // where what the set holds decides it (review rv_b57 LOW-2 of line RG-KB item b5-2).
        let held: Vec<(&ParsedSeqId, usize)> = handles
            .iter()
            .map(|handle| (handle.id, handle.item))
            .collect();
        let sure = |at: usize| handles[at].sure;
        Some(weak_match_choice_of(&held, sure).map_or(Finds::Several, Finds::One))
    }
}

/// Whether the keys of NCBI's scope find a Bioseq that has the id `held` for the id `id` (the
/// lookup of [`ScopeIndex::finds`] in a data source of that one Bioseq), before the exact rule of
/// a weak pair ([`loaded_find`] decides what the scope gets).
#[cfg(test)]
pub(crate) fn scope_finds(held: &ParsedSeqId, id: &ParsedSeqId) -> bool {
    scope_find_keys(held, id) != KeysFind::None
}

/// Which keys of [`ScopeIndex::finds`] find a Bioseq that has the id `held` for the id `id`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum KeysFind {
    /// None: the scope does not find it.
    None,
    /// An own key (`defline_set::scope_keys`): the id's handle is `held`'s.
    Own,
    /// A weak key only ([`weak_keys`]), which the exact rule of the pair narrows
    /// ([`weak_match_holds`]).
    Weak,
}

/// What NCBI's scope finds for an id in the Bioseq of a loaded database sequence
/// ([`loaded_find`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LoadedFind {
    /// The scope gets the Bioseq (a handle).
    Found,
    /// The scope does not get it (a null handle).
    NotFound,
    /// The scope gets it or not by the Seq-id handles that the run holds besides the sequence's
    /// own, which LOSAT does not know ([`loaded_find`]): every reader refuses it, in the words of
    /// [`UNSURE_FIND`], except `blast_formatter`'s `database_sequence_of`
    /// (`blast_formatter::tabular`), which refuses it with `SCOPE_ELSEWHERE`.
    Unsure,
}

/// LOSAT's words for a [`LoadedFind::Unsure`] find of an id in a sequence, after the words that
/// name that id and that sequence: the one text of each refusal of it (the scope's reads of a
/// subject, `common::database::scope_bioseq` and `ParsedSubject::scope_unsure_reason`;
/// deltablast's domain loader, the dropped query's find (`report::query_bioseq::Unsure::KeptFind`)
/// and `blast_formatter`'s other loads; `blast_formatter`'s
/// `database_sequence_of` refuses it with `SCOPE_ELSEWHERE` instead; line RG-KB item 12i-c).
pub(crate) const UNSURE_FIND: &str = "whose Bioseq NCBI BLAST+'s scope gets for that id only by \
     a name alone on the line of the Bioseq (for a pir or prf accession alone of up to 4 letters \
     then 2 to 12 digits, such as gb||AB12 for pir|AB12): NCBI BLAST+ 2.17.0 gets it or not by \
     the other Seq-ids that the run holds, which LOSAT does not know";

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:440-442
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:185-210
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
/// What NCBI's scope finds for the id `id` in the Bioseq of a loaded database sequence, whose ids
/// are `bioseq` (the definition line that `GetBioseq` builds it from) and whose definition lines
/// hold the ids that `registered` gives: the Bioseq is found where one of `bioseq` is found
/// by the keys of [`ScopeIndex::finds`]: by its handle or by a weak match that surely holds
/// ([`weak_match_holds`]); a weak match of the keys that the exact rule of the pair does not
/// take finds nothing. For a `pir` or `prf` accession alone that packs, the weak match of an id with that name and
/// nothing else (`eOnlyName`) is skipped where the tree of that id holds an unpacked accession
/// that starts with the packed accession's prefix (`GoodPrefix`, any letter case): the tree's
/// `FindMatch` returns before it. The loaded sequence holds a handle of each id of its
/// definition lines (`RegisterIds`), so one of `registered` in that tree makes it `NotFound`;
/// else the handles of the rest of the run decide (another database sequence loaded or reported
/// before, a query read with `-parse_deflines`): `Unsure`, which LOSAT refuses (line RG-KB item
/// 12i-c: NCBI 2.17.0 gets `lcl|AB12|gb||AB12 ^A pir|AB12` for `pir|AB12` alone, and not where
/// `gb|AB34|NAMEX` is reported in the same run). Where the lookup knows the run's handles'
/// unpacked accessions in that tree (`blockers`: `NameBlockers::Known`, line RG-F3 item WKF),
/// they decide that skipped match with those of `registered`, which the load registers before
/// the scope matches its Bioseq (a caller may ask before it notes the load's ids), and nothing is
/// `Unsure` (line RG-KB item 12i-d2: blast_formatter's database loads); the search programs ask
/// with `NameBlockers::Unknown`. Both answers take the one owner of the blocker rule,
/// `mask_handle::UnpackedAccessions` (line RG-KB item 12i-d, decision KB-12id-1): an `Unknown`
/// lookup asks it of the handles of `registered` alone, which are a part of the run's at any
/// lookup: a block there is sure, an open tree is not.
pub(crate) fn loaded_find<'a, I: Iterator<Item = &'a ParsedSeqId>>(
    bioseq: &[ParsedSeqId],
    registered: impl Fn() -> I,
    id: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> LoadedFind {
    let mut unsure = false;
    // The unpacked accessions of `registered`, made at the first lookup that asks them.
    let mut own_handles: Option<UnpackedAccessions> = None;
    for held in bioseq {
        match scope_find_keys(held, id) {
            KeysFind::None => {}
            KeysFind::Own => return LoadedFind::Found,
            KeysFind::Weak if weak_match_holds_with(id, held, NameBlockers::Unknown) => {
                return LoadedFind::Found
            }
            KeysFind::Weak => {
                // The keys widen the exact rule of the pair: no match, except NCBI's skipped
                // `eOnlyName` match of a packed `pir` or `prf` accession, which the tree's
                // handles decide.
                let Some((tree, Some(prefix))) = only_name_match(id, held) else {
                    continue;
                };
                // The sequence's own handles (`registered`) are held at the lookup: where they
                // block the match, it is not found; else the run's handles `blockers` decide,
                // and where they are not known for that tree, the scope gets it or not by them
                // (`Unsure`).
                let own: &UnpackedAccessions = own_handles.get_or_insert_with(|| {
                    UnpackedAccessions::of(
                        registered().filter_map(super::mask_handle::unpacked_accession),
                    )
                });
                if own.blocks(tree, prefix) {
                    continue;
                }
                match blockers.blocks_packed(tree, Some(prefix)) {
                    Some(false) => return LoadedFind::Found,
                    Some(true) => {}
                    None => unsure = true,
                }
            }
        }
    }
    if unsure {
        LoadedFind::Unsure
    } else {
        LoadedFind::NotFound
    }
}

/// [`KeysFind`] of `held` for `id`.
fn scope_find_keys(held: &ParsedSeqId, id: &ParsedSeqId) -> KeysFind {
    let (mut held_keys, mut held_len) = ([0u64; 2], 0);
    scope_keys_with(held, |key| {
        held_keys[held_len] = key;
        held_len += 1;
    });
    let (mut id_keys, mut id_len) = ([0u64; 2], 0);
    scope_keys_with(id, |key| {
        id_keys[id_len] = key;
        id_len += 1;
    });
    if held_keys[..held_len]
        .iter()
        .any(|key| id_keys[..id_len].contains(key))
    {
        return KeysFind::Own;
    }
    // `for_each_kind_key` gives at most three keys: the version's own kind and the name's two.
    let (mut held_weak, mut held_weak_len) = ([0u64; 3], 0);
    for_each_kind_key(held, |key| {
        held_weak[held_weak_len] = key;
        held_weak_len += 1;
    });
    if held_weak_len == 0 {
        return KeysFind::None;
    }
    let mut id_weak = Vec::new();
    weak_keys(id, &mut id_weak);
    if held_weak[..held_weak_len]
        .iter()
        .any(|key| id_weak.contains(key))
    {
        KeysFind::Weak
    } else {
        KeysFind::None
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3268-3330
/// The `(accession, version, name, release)` field-presence combinations of
/// `CSeq_id::GetMatchingTextseqIds` for a Textseq-id whose fields have presence `(a, v, n, r)`.
fn matching_textseq_forms(
    (a, v, n, r): (bool, bool, bool, bool),
    mut emit: impl FnMut(bool, bool, bool, bool),
) {
    if a && (v || n || r) {
        emit(true, false, false, false);
        if v && (n || r) {
            emit(true, true, false, false);
        }
        if n {
            emit(false, false, true, false);
            if v || r {
                if r {
                    emit(false, false, true, true);
                }
                emit(true, false, true, false);
                if v && r {
                    emit(true, true, true, false);
                    emit(true, false, true, true);
                }
            }
        }
    } else if n && (v || r) {
        emit(false, false, true, false);
        if v && r {
            emit(false, false, true, true);
        }
    }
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
        let forms = (
            text.accession.is_some(),
            text.version.is_some(),
            text.name.is_some(),
            text.release.is_some(),
        );
        matching_textseq_forms(forms, |accession, version, name, release| {
            let mut matching = id.clone();
            *matching.textseq_mut().expect("a Textseq-id") = TextseqId {
                accession: keep(accession, &text.accession),
                version: if version { text.version } else { None },
                name: keep(name, &text.name),
                release: keep(release, &text.release),
            };
            matches.push(matching);
        });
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

/// The 64-bit hash of a `mask_handle_key` byte slice for [`MapperHandleHashes`].
fn hash_handle_bytes(bytes: &[u8]) -> u64 {
    let mut hasher = FxHasher::default();
    hasher.write(bytes);
    hasher.finish()
}

/// The handle hash of `id` and the handle hashes of its [`matching_ids`] (at most 7 for any
/// Seq-id), computed on the stack without per-id heap allocations for
/// `report::serial::seqalign::subject_remap_stop`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct MapperHandleHashes {
    own: u64,
    matching: [u64; 7],
    matching_len: u8,
}

impl MapperHandleHashes {
    fn matching(&self) -> &[u64] {
        &self.matching[..usize::from(self.matching_len)]
    }

    fn push(&mut self, hash: u64) {
        let idx = usize::from(self.matching_len);
        self.matching[idx] = hash;
        self.matching_len += 1;
    }

    /// Sound handle-hash prefilter for [`mapper_synonyms`]: any pair `(a, b)` with
    /// `mapper_synonyms(a, b)` is guaranteed to pass `may_match`, and every flagged pair is
    /// confirmed by exact [`mapper_synonyms`].
    pub(crate) fn may_match(&self, other: &Self) -> bool {
        self.own == other.own
            || other.matching().contains(&self.own)
            || self.matching().contains(&other.own)
    }
}

/// Computes `id`'s own `CSeq_id_Handle` hash and the handle hashes of its [`matching_ids`], using
/// the same rules as [`mapper_synonyms`] without allocating `ParsedSeqId` or `Vec<u8>` copies.
pub(crate) fn mapper_handle_hashes(id: &ParsedSeqId) -> Option<MapperHandleHashes> {
    let own = exact_handle_key(id)?;
    let mut out = MapperHandleHashes {
        own,
        matching: [0; 7],
        matching_len: 0,
    };
    if let Some(text) = id.textseq() {
        let forms = (
            text.accession.is_some(),
            text.version.is_some(),
            text.name.is_some(),
            text.release.is_some(),
        );
        matching_textseq_forms(forms, |a, v, n, r| {
            if let Some(hash) = with_textseq_handle_key(
                id,
                a.then_some(text.accession.as_deref()).flatten(),
                v.then_some(text.version).flatten(),
                n.then_some(text.name.as_deref()).flatten(),
                r.then_some(text.release.as_deref()).flatten(),
                hash_handle_bytes,
            ) {
                out.push(hash);
            }
        });
        return Some(out);
    }
    let push_matching_object =
        |out: &mut MapperHandleHashes, db: Option<&[u8]>, tag: &ObjectId| match tag {
            ObjectId::Id(n) => {
                use std::io::Write;
                let mut buf = [0u8; 16];
                let mut cur: &mut [u8] = &mut buf;
                write!(cur, "{n}").expect("i32 decimal fits in 16 bytes");
                let rem = cur.len();
                let len = buf.len() - rem;
                out.push(with_object_handle_key(
                    id,
                    db,
                    ObjectTagRef::Str(&buf[..len]),
                    hash_handle_bytes,
                ));
            }
            ObjectId::Str(text) => {
                let n = crate::ncbi_str::string_to_non_negative_int(text);
                if n > 0 && !matches!(text[0], b'0' | b'+') {
                    out.push(with_object_handle_key(
                        id,
                        db,
                        ObjectTagRef::Id(n),
                        hash_handle_bytes,
                    ));
                }
            }
        };
    match id {
        ParsedSeqId::Pdb(pdb) if pdb.rel.is_some() => {
            let without_rel = ParsedSeqId::Pdb(PdbSeqId {
                rel: None,
                ..pdb.clone()
            });
            if let Some(hash) = with_handle_key(&without_rel, hash_handle_bytes) {
                out.push(hash);
            }
        }
        ParsedSeqId::General(dbtag) => {
            push_matching_object(&mut out, Some(&dbtag.db), &dbtag.tag);
        }
        ParsedSeqId::Local(tag) => {
            push_matching_object(&mut out, None, tag);
        }
        _ => {}
    }
    Some(out)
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
    let (Some(a_handle), Some(b_handle)) = (mapper_handle(a), mapper_handle(b)) else {
        return false;
    };
    a_handle == b_handle
        || among_matching_handles(b, &a_handle)
        || among_matching_handles(a, &b_handle)
}

/// The `CSeq_id_Handle` of `id` as a Seq-loc mapper without a scope keys it
/// ([`super::mask_handle::mask_handle_key`]).
fn mapper_handle(id: &ParsedSeqId) -> Option<Vec<u8>> {
    mask_handle_key(id).ok().flatten()
}

/// Whether the handle `wanted` is that of one of `id`'s [`matching_ids`].
fn among_matching_handles(id: &ParsedSeqId, wanted: &[u8]) -> bool {
    matching_ids(id)
        .iter()
        .any(|matching| mapper_handle(matching).as_deref() == Some(wanted))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1540-1546,1630-1637,1855-1860
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:1403-1436
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_loc_mapper_base.cpp:2222-2226,2259-2280
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:355-365,1014-1022
/// Whether `-subject_loc`'s remap of a Seq-align (`s_RemapToSubjectLoc`) leaves its subject row
/// at the searched interval's coordinates, for the query's Seq-align id `query` and the
/// subject's `subject`. The mapper, which has no scope, keys its mapping by the subject's handle
/// and gives it the handles of the subject's [`matching_ids`]; reading the alignment it asks
/// every row's sequence type, so the query's handle and those of the query's matching ids go to
/// the query (`CollectSynonyms` overwrites a matching id's entry), unless the query's handle is
/// one of the subject's already. Where the subject's handle is one of the query's matching ids,
/// the subject row then names the query, which the mapping does not hold, and stays as it is:
/// `gb|X|` searched for `gb|X.1|`, `gb||N` for `gb|X.1|N`, `gb|X.1|` for `gb|X.1|N`,
/// `emb|AB000007|` for `gb|AB000007.1|` (one packed handle), `sp||N` for `sp|P1.1|N` (line WUX
/// item D-59-3, probe `wux59/sloc/rule`, NCBI 2.17.0). Not `gb|X.1|N` for `gb||N` nor
/// `pir|ABCD|` for `pir||ABCD` (the query matches nothing less specific), nor `sp|P1|` for
/// `sp|P1.1|N` (FASTA's `sp|` sets a release that the matching forms drop). Such a subject is
/// one that the scope finds weakly as that query ([`weak_match_holds`]).
pub(crate) fn subject_remap_kept(query: &ParsedSeqId, subject: &ParsedSeqId) -> bool {
    let (Some(query_handle), Some(subject_handle)) = (mapper_handle(query), mapper_handle(subject))
    else {
        return false;
    };
    query_handle != subject_handle
        && !among_matching_handles(subject, &query_handle)
        && among_matching_handles(query, &subject_handle)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395 (the reader
// adds each query to its scope, priority 9, before the BLAST database loader, priority 80)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866 (a record writer
// looks the reported sequence up once, by its Seq-align id)
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498 (the
// description lines look the display id up again)
/// The keys by which NCBI's scope looks a reported sequence up among the queries of its scope
/// ([`QueryFinds::found`], [`QueryFinds::display_found`]), made once per reported sequence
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
    pub(crate) generated: Option<NonZeroUsize>,
    /// The key of the letters of a local string Seq-align id as they are (`spelling_key`).
    pub(crate) spelling: Option<u64>,
    /// Whether an id of the sequence, whichever, is an accession without a version
    /// (`query_bioseq::FoundShown::has_loaded`).
    pub(crate) versionless: bool,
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
            keys.generated = generated_number(alignment).and_then(NonZeroUsize::new);
            keys.spelling = Some(spelling_key(text));
        }
        keys
    }

    /// The keys that the find `find` of the sequence ([`QueryFinds::record_found`]) is by: each
    /// query that it is of holds one of them ([`QueryIndex::finds_as`]).
    pub(crate) fn of_find(&self, find: RecordFound) -> &[u64] {
        match (find.own, find.found.weak()) {
            (true, false) => &self.own,
            (true, true) => &self.weak,
            (false, false) => &self.display,
            (false, true) => &self.display_weak,
        }
    }
}

/// What NCBI's scope finds for a reported sequence's id among the queries of its scope
/// ([`QueryFinds::found`]).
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
    /// A query or several of a scope that keeps only the keys of its queries' ids
    /// ([`ScopeKeySet`]), by an id that the scope takes for the reported one (`weak` as `Query`'s).
    Unnumbered { weak: bool },
}

impl Found {
    /// Whether the scope finds the query or queries weakly (`Later`: by the id itself).
    pub(crate) fn weak(self) -> bool {
        match self {
            Found::Query { weak, .. } | Found::Several { weak } | Found::Unnumbered { weak } => {
                weak
            }
            Found::Later => false,
        }
    }
}

/// What a scope finds among its queries for a reported sequence by its Seq-align id (`own`), else
/// by its display id ([`QueryFinds::record_found`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct RecordFound {
    pub(crate) found: Found,
    /// Whether by the Seq-align id ([`QueryFinds::found`]), not by the display id alone.
    pub(crate) own: bool,
}

/// What a scope of NCBI's finds among its queries for a reported sequence, as the readers of a
/// searched query's scope ask it (`query_batch::QueryScopes::of_query`; fix 4 of line XT item
/// X7-2a-1): a scope of the run or of shown records ([`QueryIndex`]), or a scope of one batch once
/// its batch is added ([`ScopeKeySet`]), whose readers ask no more than whether a query is found
/// and whether weakly (`remaining-gaps-20261112/X/xt/x7/x72a/fix4/CONSUMERS.md`). Borrowed and
/// matched per lookup (decision XT-X7-2a1-17).
#[derive(Clone, Copy, Debug)]
pub(crate) enum QueryFinds<'a> {
    /// The keys alone of a finished scope of one batch.
    Keys(&'a ScopeKeySet),
    /// The ids by number of a scope of the run or of shown records.
    Index(&'a QueryIndex),
}

impl QueryFinds<'_> {
    /// [`QueryIndex::found`] (of the keys alone: [`Found::Unnumbered`]).
    pub(crate) fn found(self, keys: &ReportedKeys) -> Option<Found> {
        match self {
            QueryFinds::Keys(set) => set.finds_keys(&keys.own, &keys.weak),
            QueryFinds::Index(index) => index.found(keys),
        }
    }

    /// [`QueryIndex::display_found`] (of the keys alone: [`Found::Unnumbered`]).
    pub(crate) fn display_found(self, keys: &ReportedKeys) -> Option<Found> {
        match self {
            QueryFinds::Keys(set) => set.finds_keys(&keys.display, &keys.display_weak),
            QueryFinds::Index(index) => index.display_found(keys),
        }
    }

    /// [`QueryIndex::display_found_beside_weak`]; `false` of the keys alone, which number no query.
    pub(crate) fn display_found_beside_weak(self, keys: &ReportedKeys) -> bool {
        match self {
            QueryFinds::Keys(_) => false,
            QueryFinds::Index(index) => index.display_found_beside_weak(keys),
        }
    }

    /// [`QueryFinds::found`] without the queries that have the Seq-align id itself: what the scope
    /// finds weakly, which the query of that id hides there.
    pub(crate) fn found_weakly(self, keys: &ReportedKeys) -> Option<Found> {
        match self {
            QueryFinds::Keys(set) => set.finds_keys(&[], &keys.weak),
            QueryFinds::Index(index) => {
                QueryIndex::of_items(index.shown.finds_keys(&[], &keys.weak))
            }
        }
    }

    /// [`QueryFinds::display_found`] without the queries that have the display id itself: what
    /// the scope finds weakly, which the query of that id hides there.
    pub(crate) fn display_found_weakly(self, keys: &ReportedKeys) -> Option<Found> {
        match self {
            QueryFinds::Keys(set) => set.finds_keys(&[], &keys.display_weak),
            QueryFinds::Index(index) => {
                QueryIndex::of_items(index.shown.finds_keys(&[], &keys.display_weak))
            }
        }
    }

    /// Whether the scope can find a query by the Seq-id `id`, itself or weakly.
    pub(crate) fn finds_id(self, id: &ParsedSeqId) -> bool {
        let keys = ReportedKeys::of(id, None);
        self.found(&ReportedKeys {
            generated: None,
            ..keys
        })
        .is_some()
    }

    /// The number of the first query that has one of the keys `keys` of an id: the first added that
    /// holds the id itself for its own keys (`defline_set::scope_keys`), that the id matches weakly
    /// for its weak keys ([`weak_keys`]); `None` where none does, or where the scope keeps the keys
    /// alone.
    pub(crate) fn first_holder(self, keys: &[u64]) -> Option<usize> {
        match self {
            QueryFinds::Keys(_) => None,
            QueryFinds::Index(index) => (keys.iter())
                .filter_map(|&key| index.first_holder(key))
                .min(),
        }
    }

    /// Whether a query numbered below `end` has one of the keys `keys` (of the keys alone, which
    /// number no query: any query).
    fn holds_before(self, keys: &[u64], end: usize) -> bool {
        match self {
            QueryFinds::Keys(set) => set.holds_any(keys),
            QueryFinds::Index(index) => index.shown.holds_before(keys, end),
        }
    }

    /// What the scope finds for a reported sequence with the keys `keys` by its Seq-align id
    /// ([`QueryFinds::found`]), else by its display id ([`QueryFinds::display_found`]): the find
    /// of a `-subject` record that `query_batch::SubjectFinds::resolve` judges.
    pub(crate) fn record_found(self, keys: &ReportedKeys) -> Option<RecordFound> {
        match self.found(keys) {
            Some(found) => Some(RecordFound { found, own: true }),
            None => self
                .display_found(keys)
                .map(|found| RecordFound { found, own: false }),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313 (cited at
// `common::database::stop_lookup_unsure`: the formatter keeps its scope after a batch in outfmt
// 5 only)
/// The queries that NCBI's scope holds at the prefetch of a batch, as a scope of `-parse_deflines`
/// queries has their ids (`query_batch::QueryScopes::at_prefetch`): in the run's scope those of
/// the batch and of the batches before it, numbered below `end`; a query of a later batch, which
/// the scope may hold already, is none of them, and hides no other that has the same id.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FindsAtPrefetch<'a> {
    finds: QueryFinds<'a>,
    end: usize,
}

impl<'a> FindsAtPrefetch<'a> {
    /// The queries of `finds` numbered below `end` (every query of the keys alone).
    pub(crate) fn new(finds: QueryFinds<'a>, end: usize) -> Self {
        Self { finds, end }
    }

    /// Whether these queries surely find a reported sequence with the keys `keys`:
    /// [`QueryIndex::surely_finds`] of an index of them.
    pub(crate) fn surely_finds(self, keys: &ReportedKeys) -> bool {
        self.finds.holds_before(&keys.own, self.end)
    }

    /// Whether these queries find a reported sequence with the keys `keys`, by the id itself or
    /// weakly: whether [`QueryIndex::found`] of an index of them is `Some`.
    pub(crate) fn finds(self, keys: &ReportedKeys) -> bool {
        self.surely_finds(keys) || self.finds.holds_before(&keys.weak, self.end)
    }
}

/// The keys of the ids of a scope's queries alone, sorted, own and weak in one block (apart by
/// their hash inputs, [`ScopeIndex`]): 8 bytes a key, with no number of the query that has a key
/// (`QueryIndex::finish`). It finds a query ([`Found::Unnumbered`]) where the [`QueryIndex`] that
/// it was made of finds one or several, by the id itself or weakly as there.
#[derive(Clone, Debug, Default)]
pub(crate) struct ScopeKeySet {
    keys: Box<[u64]>,
}

impl ScopeKeySet {
    fn holds_any(&self, keys: &[u64]) -> bool {
        keys.iter().any(|key| self.keys.binary_search(key).is_ok())
    }

    /// What the own keys `own` and the weak keys `weak` find (`ScopeIndex::finds_keys`).
    fn finds_keys(&self, own: &[u64], weak: &[u64]) -> Option<Found> {
        if self.holds_any(own) {
            Some(Found::Unnumbered { weak: false })
        } else {
            self.holds_any(weak)
                .then_some(Found::Unnumbered { weak: true })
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
        index.settle();
        index
    }

    /// Adds the id `id` of the query `item` (not below a query added before).
    pub(crate) fn add(&mut self, item: usize, id: &ParsedSeqId) {
        self.shown.add(item, id);
        self.len = self.len.max(item + 1);
    }

    /// `add` of an id whose own keys (`defline_set::scope_keys`) the caller made: `own`
    /// ([`ScopeIndex::add_keys`]). The first query before `item` that held an own key of the id.
    pub(crate) fn add_keys(&mut self, item: usize, own: &[u64], id: &ParsedSeqId) -> Option<usize> {
        self.len = self.len.max(item + 1);
        self.shown.add_keys(item, own, id)
    }

    /// The keys of these queries alone ([`ScopeKeySet`]), for a scope that takes no more queries
    /// and whose readers ask no more of it (`query_batch::QueryScopes`' scope of one batch). Its
    /// queries have no spellings or later batches (`add_spelling`, `with_later`), which only the
    /// scopes of generated ids have.
    pub(crate) fn finish(self) -> ScopeKeySet {
        debug_assert!(self.spellings.is_empty() && self.later.is_none());
        ScopeKeySet {
            keys: self.shown.into_keys(),
        }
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

    /// Whether a query has the key `key` ([`ScopeIndex::holds`]).
    #[cfg(test)]
    pub(crate) fn holds(&self, key: u64) -> bool {
        self.shown.holds(key)
    }

    /// The first query with the own key `key` ([`ScopeIndex::first_holder`]).
    pub(crate) fn first_holder(&self, key: u64) -> Option<usize> {
        self.shown.first_holder(key)
    }

    /// Whether several queries have one own key of the ids `ids` ([`Held`]).
    pub(crate) fn several_hold(&self, ids: &[ParsedSeqId]) -> bool {
        ids.iter().any(|id| {
            let own = OwnKeys::of(id);
            (own.keys().iter()).any(|&key| self.shown.get(key).is_some_and(|held| held & 1 == 1))
        })
    }

    /// Settles the ids added since the last call ([`ScopeIndex::settle`]).
    pub(crate) fn settle(&mut self) {
        self.shown.settle();
    }

    /// The bytes that the keys of the queries take ([`ScopeIndex`]).
    #[cfg(test)]
    pub(crate) fn key_bytes(&self) -> usize {
        self.shown.bytes()
    }

    /// The number of keys of the queries' ids, own and weak.
    #[cfg(test)]
    pub(crate) fn key_count(&self) -> usize {
        self.shown.len()
    }

    /// Adds the queries of `part`, numbered as they are (after these: a query scope's part of a
    /// batch that its reader added, `query_batch::QueryScope::absorb`), as if each had been added
    /// here ([`ScopeIndex::insert`]: a key that another query has holds several).
    pub(crate) fn absorb(&mut self, part: &QueryIndex) {
        debug_assert!(part.spellings.is_empty() && part.later.is_none());
        self.shown.extend(&part.shown, 0);
        self.len = self.len.max(part.len);
    }

    /// [`ScopeIndex::shares_kinds`] of the queries' ids.
    pub(crate) fn shares_kinds(&self) -> bool {
        self.shown.shares_kinds()
    }

    /// The name-kind presence mask of the queries' ids ([`name_kind_bit`]), by which a reader
    /// skips the lookups of a name of the other kind ([`holds_other_name_kind`]).
    pub(crate) fn name_kinds(&self) -> u8 {
        self.shown.name_kinds
    }

    /// Adds the queries of `other`, numbered after these.
    pub(crate) fn extend(&mut self, other: &QueryIndex) {
        self.shown.extend(&other.shown, self.len);
        self.len += other.len;
        self.spellings.extend(other.spellings.iter().copied());
    }

    /// Numbers the next query `first` (not below the number of the next query,
    /// [`QueryIndex::add`]): the queries before it that are not added hold no ids, as where
    /// `extend` adds an index of queries numbered from 0 after `first` queries.
    pub(crate) fn number_next(&mut self, first: usize) {
        debug_assert!(first >= self.len);
        self.len = first;
    }

    /// What the scope finds among these queries for a reported sequence with the keys `keys` by
    /// its Seq-align id (the record writers' lookup); `None`: the BLAST database loader answers.
    pub(crate) fn found(&self, keys: &ReportedKeys) -> Option<Found> {
        Self::of_items(self.shown.finds_keys(&keys.own, &keys.weak)).or_else(|| {
            let later = self.later.as_ref()?;
            keys.generated
                .filter(|number| later.contains(&number.get()))
                .map(|_| Found::Later)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1507
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// Whether [`Self::found`] finds one query by an own key of the Seq-align id while the id
    /// matches another query weakly: by its name alone (`sp||QZ1_HUMAN` beside
    /// `sp|Q9ZZZ1|QZ2_HUMAN` for `sp|Q9ZZZ1|QZ1_HUMAN`), or by its accession with a version where
    /// it has none. Unless the one query holds the id's own handle, NCBI's walk of the matching
    /// handles decides between them ([`Self::first_added`]).
    pub(crate) fn found_beside_weak(&self, keys: &ReportedKeys) -> bool {
        self.beside_weak(&keys.own, &keys.weak)
    }

    /// [`Self::found_beside_weak`] of [`Self::display_found`].
    pub(crate) fn display_found_beside_weak(&self, keys: &ReportedKeys) -> bool {
        self.beside_weak(&keys.display, &keys.display_weak)
    }

    fn beside_weak(&self, own: &[u64], weak: &[u64]) -> bool {
        let (Some(Finds::One(own)), false) = self.shown.finds_keys(own, &[]) else {
            return false;
        };
        match self.shown.finds_keys(&[], weak).0 {
            Some(Finds::One(weak)) => weak != own,
            Some(Finds::Several) => true,
            None => false,
        }
    }

    /// Whether the scope surely finds a query for a reported sequence with the keys `keys` by its
    /// Seq-align id: a query of these by an id that it takes for the reported one, not a later
    /// batch's ([`Found::Later`]: at a batch's prefetch NCBI's scope does not hold it yet; review 2
    /// of line XT item X7-2a-1, N1). A weak find is not sure: the weak keys are a superset of
    /// NCBI's weak match where NCBI skips the lookup for an accession that packs
    /// ([`weak_keys`]; its release rule is NCBI's: `sp|P0C000|NAMEA_HUMAN` finds no query
    /// `gb||NAMEA_HUMAN`, whose id has no release), so the readers that act on the answer instead
    /// of refusing ask this one: a subject that NCBI's prefetch then neither looks up nor loads
    /// (`ParsedSubject::hidden_by_query`, `common::database::batch_prefetch`).
    pub(crate) fn surely_finds(&self, keys: &ReportedKeys) -> bool {
        matches!(
            self.found(keys),
            Some(Found::Query { weak: false, .. } | Found::Several { weak: false })
        )
    }

    /// What the scope finds among these queries by the display id of a reported sequence with the
    /// keys `keys` (the description lines' second lookup).
    pub(crate) fn display_found(&self, keys: &ReportedKeys) -> Option<Found> {
        Self::of_items(self.shown.finds_keys(&keys.display, &keys.display_weak))
    }

    /// Whether these queries find a reported sequence with the keys `keys` as `find` does: by the
    /// same id of it (its Seq-align id where `find.own`, `found`; else its display id,
    /// `display_found`) and as weakly ([`Found::weak`]). Of a scope of one query's ids: whether
    /// the record of a find of several or unnumbered queries holds that query, which
    /// `query_batch::SubjectFinds::resolve` names where it is the first query read so held.
    pub(crate) fn finds_as(&self, keys: &ReportedKeys, find: RecordFound) -> bool {
        let found = if find.own {
            self.found(keys)
        } else {
            self.display_found(keys)
        };
        found.is_some_and(|found| found.weak() == find.found.weak())
    }

    /// The one query that the scope finds among these queries, numbered in the order NCBI's
    /// scope adds them, for `sought` (an id and its own keys) where `found` or `display_found`
    /// finds several ([`ScopeIndex::finds_added`]: the first added that holds the id's own
    /// handle, else the first added of the weak handle that NCBI's walk takes; `handles`, `added`
    /// and `ids_of` as there): `None` where the walk ends at two. A search program's lookup,
    /// whose handles' unpacked accessions are not known ([`NameBlockers::Unknown`], as the weak
    /// keys of `found` and `display_found`, [`weak_keys`]).
    pub(crate) fn first_added<'i, 'j, A, I>(
        &self,
        sought: (&OwnKeys, &ParsedSeqId),
        handles: &OnceCell<AddedHandles>,
        added: impl FnOnce() -> A,
        ids_of: impl Fn(usize) -> I,
    ) -> Option<usize>
    where
        A: IntoIterator<Item = (usize, &'i ParsedSeqId)>,
        I: IntoIterator<Item = &'j ParsedSeqId>,
    {
        match self
            .shown
            .finds_added(sought, NameBlockers::Unknown, handles, added, ids_of)?
        {
            Finds::One(item) => Some(item),
            Finds::Several => None,
        }
    }

    fn of_items((finds, weak): (Option<Finds>, bool)) -> Option<Found> {
        Some(match finds? {
            Finds::One(item) => Found::Query { item, weak },
            Finds::Several => Found::Several { weak },
        })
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
                    .is_some_and(|later| later.contains(&number.get()))
                    && spelling == spelling_key(format!("Query_{number}").as_bytes())
            })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 463
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:157-163
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1447
/// The handles ([`query_handle_into`]) of the ids of a query scope's records whose own key also
/// holds the ids of other handles ([`own_key_merges`]), by which the first record that holds each
/// is found (line RG-XT item pp-names-distinct-bioseq). NCBI's reader adds each record to its scope
/// (`AddTopLevelSeqEntry`) before it reads the length of the record's Seq-loc id, the best of its
/// ids (`FindBestChoice` with `BestRank`), in the scope (`GetLength`); the scope finds the Bioseq
/// of an id by its handle first (`x_FindBestTSE` of the exact handle, the first added of the
/// Bioseqs that hold it), and the record itself holds it. So a record repeats an earlier one only
/// where that record holds the handle itself: `gb|X.1|KCNB` after `gb|X.1|KCNA` or `ref|X.1|`
/// after `gb|X.1|` is a Bioseq of its own, though the own key of each pair is one (NCBI BLAST+
/// 2.17.0, probe of the item: blastp, blastn, blastx, tblastn and deltablast search the second
/// record's own letters; `gb|X.1|kcna` after `gb|X.1|KCNA` and `emb|X.1|` after `gb|X.1|`, one
/// handle each, the first record's), as is a local `id 5` after `str "5"` (one own key, two
/// handles; a FASTA defline reads `lcl|5` as `id 5`, `lcl|05` as a string of its own key). The
/// ids of other handles hold nothing here.
///
/// Two ids of one handle have one own key (`defline_set::scope_keys` reads the accession with its
/// version, the tag or the patent's number without case, as the handle reads them without case or
/// exactly), so the first record of an own key ([`QueryIndex::first_holder`]) is the first of each
/// handle that it holds, and a handle of the key that it does not hold is first held by a later
/// record. The store keeps every handle that it lists, whole (its form, [`query_handle_into`]),
/// and tells two handles apart by their forms alone (review of the item's store: a 64-bit hash of
/// a handle, which two handles can share, tells no handle: the two names of `gb|AB600001.1|` of
/// `query_batch_tests`' `two_handles_whose_hashes_are_equal_are_two_bioseqs` share their `FxHash`,
/// as do those of the rows `db.ppn.*.fxhash.*`). It keeps the handles of the first records of their
/// own keys in a list in the records' order (`first_records` beside `first_forms`, each form after
/// its length, one after another in blocks whose room never changes, [`FormBlocks`]: added with
/// no lookup, as every record of distinct ids adds its handles, never copied to grow, and
/// compared byte for byte), and only the first record of each other handle in a
/// table (`others`: a record adds to it only where an earlier record holds its own key by another
/// handle), found by a key of the form and confirmed by the form, as `AddedHandles` keeps its
/// handles. The handles come made, once a record, by the records' one reader
/// (`query_batch::BatchCount`), whose questions alone ask this store: of a scope of one batch,
/// or of the run's scope of the queries while the run reads its records, where the reader adds a
/// batch's records to a part of its own ([`HandlesBefore`]: the run's store of the records before
/// them) that the run's store takes ([`QueryHandles::absorb`]). Kept apart from the scope's
/// [`QueryIndex`], whose keys a scope of one batch keeps for the run ([`QueryIndex::finish`]):
/// these go with the scope.
///
/// `AddedHandles` is the lookups' store ([`ScopeIndex::finds_added`]) of the same rule of
/// `x_GetSeqMatch`, that the first added Bioseq that holds the handle is taken. It is a separate
/// store because the lookups ask after the records are added: they confirm a key by the records'
/// ids and walk the weak handles, neither of which the reader needs, and folding the two would
/// keep every record's ids for the scope's life.
#[derive(Clone, Debug)]
pub(crate) struct QueryHandles {
    /// The records that were first with an own key of one of their ids, in the records' order
    /// (one entry per such id, beside its handle in `first_forms`).
    first_records: Vec<u32>,
    /// The handle of each entry of `first_records`, in order: its form after its length (LEB128).
    first_forms: FormBlocks,
    /// Where in `first_forms` the entries `0`, `FORM_MARK`, `2 * FORM_MARK`, ... begin.
    marks: Vec<FormPlace>,
    /// The first record of each handle not in `first_records` (one of an own key that an earlier
    /// record holds by another handle, or of a record whose number does not fit `first_records`):
    /// by the key of its form (`key_of`), its entry in `other_records`, the first of that key.
    others: FxHashMap<u64, usize>,
    /// The entries of `others`, in the order added: the record and where its handle's form lies in
    /// `other_forms`.
    other_records: Vec<OtherHandle>,
    other_forms: Vec<u8>,
    /// The entries whose key an earlier entry has in `others` (two forms of one key), with the
    /// key, in the order added; empty but for such a pair.
    collided: Vec<(u64, usize)>,
    /// The key of a form in `others` (`hash_handle_bytes`; a test's own, to give forms one key).
    key_of: fn(&[u8]) -> u64,
}

/// An entry of [`QueryHandles`]' table of other handles: the record and where its handle's form
/// lies in the table's forms.
#[derive(Clone, Copy, Debug)]
struct OtherHandle {
    record: usize,
    start: usize,
    end: usize,
}

/// Every how many entries [`QueryHandles`] marks where an entry's form begins.
const FORM_MARK: usize = 32;

impl Default for QueryHandles {
    fn default() -> Self {
        Self::keyed(hash_handle_bytes)
    }
}

/// The handles of the records of a query scope before the records of a store ([`QueryHandles`])
/// that a reader adds to: the scope's store `store` of the records numbered below `below` (it may
/// hold later records too, a scope read before the search: those are not asked), `None` where the
/// store's records are the scope's first.
#[derive(Clone, Copy, Debug)]
pub(crate) struct HandlesBefore<'s> {
    pub(crate) store: Option<&'s QueryHandles>,
    pub(crate) below: usize,
}

#[cfg(test)]
impl HandlesBefore<'static> {
    /// No records before the store's.
    pub(crate) const NONE: Self = HandlesBefore {
        store: None,
        below: 0,
    };
}

impl<'s> HandlesBefore<'s> {
    /// The store that holds the handles of the record `record`: the one before, or `own`.
    fn of<'a>(&self, own: &'a QueryHandles, record: usize) -> Option<&'a QueryHandles>
    where
        's: 'a,
    {
        if record < self.below {
            self.store
        } else {
            Some(own)
        }
    }

    /// The first record before `below` added with the handle whose form is `form` in `others`.
    fn other_before(&self, form: &[u8]) -> Option<usize> {
        self.store?
            .other(form)
            .filter(|&record| record < self.below)
    }
}

/// The forms of [`QueryHandles`]' list, each after its length (LEB128), one after another in blocks
/// whose room is set when they open and never changes: a form that does not fit the last block
/// opens a new one with room for the larger of it and an eighth of the forms before, and the forms
/// of a store that another takes (`append`) go to its last block where they all fit, else to one
/// new block with room for the larger of them and an eighth of its forms. So no block is copied to
/// grow: a form is written once into its store, and once more into the run's store that takes it;
/// the room left unused is at most an eighth of the forms' bytes in the last block and, in each
/// block before, less than what did not fit it. (One buffer that grew by an eighth copied its forms
/// at each growth: 2.56 MB allocated for the 255 kB of forms of a batch of 10,000 records, pdaccn
/// of the item's p4ab, whose peak RSS rose by about 1 MiB with them where the live heap at the peak
/// was dev's.)
#[derive(Clone, Debug, Default)]
struct FormBlocks {
    blocks: Vec<Vec<u8>>,
    /// The bytes written to the blocks.
    len: usize,
}

/// Where a form of [`FormBlocks`] begins: its block and its first byte there (its length's).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct FormPlace {
    block: usize,
    at: usize,
}

impl FormBlocks {
    /// Writes `form` after its length, where it fits ([`FormBlocks`]); the place where it begins.
    fn push(&mut self, form: &[u8]) -> FormPlace {
        let mut length = [0u8; 10];
        let mut used = 0;
        let mut len = form.len();
        while len >= 0x80 {
            length[used] = (len & 0x7f) as u8 | 0x80;
            used += 1;
            len >>= 7;
        }
        length[used] = len as u8;
        used += 1;
        let need = used + form.len();
        if self
            .blocks
            .last()
            .is_none_or(|block| block.capacity() - block.len() < need)
        {
            self.blocks.push(Vec::with_capacity(need.max(self.len / 8)));
        }
        let block = self.blocks.len() - 1;
        let last = &mut self.blocks[block];
        let at = last.len();
        last.extend_from_slice(&length[..used]);
        last.extend_from_slice(form);
        self.len += need;
        FormPlace { block, at }
    }

    /// The form that begins at `place` ([`push`](Self::push)), and the place where the next begins.
    fn read(&self, place: FormPlace) -> (&[u8], FormPlace) {
        let block = &self.blocks[place.block];
        let (mut len, mut shift, mut at) = (0usize, 0, place.at);
        loop {
            let byte = block[at];
            at += 1;
            len |= usize::from(byte & 0x7f) << shift;
            if byte < 0x80 {
                break;
            }
            shift += 7;
        }
        let end = at + len;
        // Each block ends where its last form does: the next form opened the next block.
        let next = if end == block.len() {
            FormPlace {
                block: place.block + 1,
                at: 0,
            }
        } else {
            FormPlace {
                block: place.block,
                at: end,
            }
        };
        (&block[at..end], next)
    }

    /// The place where a form that opens a block after these would begin: after the last form.
    #[cfg(test)]
    fn end(&self) -> FormPlace {
        FormPlace {
            block: self.blocks.len(),
            at: 0,
        }
    }

    /// Writes the forms of `other` after these, in their order, into the last block where they all
    /// fit, else into one new block with room for the larger of them and an eighth of these
    /// ([`FormBlocks`]); the place where the first begins (`None`: `other` has none).
    fn append(&mut self, other: &FormBlocks) -> Option<FormPlace> {
        if other.len == 0 {
            return None;
        }
        if self
            .blocks
            .last()
            .is_none_or(|block| block.capacity() - block.len() < other.len)
        {
            self.blocks
                .push(Vec::with_capacity(other.len.max(self.len / 8)));
        }
        let block = self.blocks.len() - 1;
        let last = &mut self.blocks[block];
        let at = last.len();
        // Each block holds whole forms: theirs one after another are the forms in order.
        for forms in &other.blocks {
            last.extend_from_slice(forms);
        }
        self.len += other.len;
        Some(FormPlace { block, at })
    }

    /// The bytes of room that the blocks hold (`Vec::capacity`), for the tests of the room.
    #[cfg(test)]
    fn room(&self) -> usize {
        self.blocks.iter().map(Vec::capacity).sum()
    }
}

impl QueryHandles {
    /// An empty store whose table finds a form by the key `key_of` of it (`hash_handle_bytes`).
    pub(crate) fn keyed(key_of: fn(&[u8]) -> u64) -> Self {
        Self {
            first_records: Vec::new(),
            first_forms: FormBlocks::default(),
            marks: Vec::new(),
            others: FxHashMap::default(),
            other_records: Vec::new(),
            other_forms: Vec::new(),
            collided: Vec::new(),
            key_of,
        }
    }

    /// Adds `handle`, the handle of an id of the record `item` (not below a record added before;
    /// [`query_handle_into`] of the id): nothing for `None`, an id whose own key is its handle.
    /// `earlier`: the first record before `item` that holds the own key of the id
    /// ([`QueryIndex::add_keys`] as it adds the id, or the scope's records before this store's,
    /// `before`), `None` where none does. Whether such a record does not hold the handle, nor any
    /// other record before `item`: a record of another handle, whose id `CSeq_id::Match` may still
    /// take for the id (`query_batch::QueryScope::add_version_form` notes the other forms so).
    pub(crate) fn add(
        &mut self,
        before: HandlesBefore<'_>,
        item: usize,
        handle: Option<&[u8]>,
        earlier: Option<usize>,
    ) -> bool {
        let Some(form) = handle else {
            return false;
        };
        match earlier {
            None => {
                match u32::try_from(item) {
                    Ok(record) => self.push_first(record, form),
                    Err(_) => {
                        if self.other(form).is_none() {
                            self.push_other(item, form);
                        }
                    }
                }
                false
            }
            Some(first)
                if before
                    .of(self, first)
                    .is_some_and(|store| store.first_holds(first, form)) =>
            {
                false
            }
            Some(_) if before.other_before(form).is_some() || self.other(form).is_some() => false,
            Some(_) => {
                self.push_other(item, form);
                true
            }
        }
    }

    /// Lists the handle whose form is `form` of the record `record`, first with its own key.
    fn push_first(&mut self, record: u32, form: &[u8]) {
        let place = self.first_forms.push(form);
        if self.first_records.len().is_multiple_of(FORM_MARK) {
            self.marks.push(place);
        }
        self.first_records.push(record);
    }

    /// Adds the handle whose form is `form` of the record `record` to the table of other handles
    /// (which does not hold it).
    fn push_other(&mut self, record: usize, form: &[u8]) {
        let key = (self.key_of)(form);
        let at = self.other_records.len();
        let start = self.other_forms.len();
        self.other_forms.extend_from_slice(form);
        self.other_records.push(OtherHandle {
            record,
            start,
            end: self.other_forms.len(),
        });
        match self.others.entry(key) {
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(at);
            }
            std::collections::hash_map::Entry::Occupied(_) => self.collided.push((key, at)),
        }
    }

    /// The record of the table of other handles that holds the handle whose form is `form`: of
    /// the entries under the form's key (`others`, then `collided`, in the order added) the one
    /// whose form it is, as a key is only a hash of the form.
    fn other(&self, form: &[u8]) -> Option<usize> {
        let key = (self.key_of)(form);
        let &first = self.others.get(&key)?;
        std::iter::once(first)
            .chain(
                self.collided
                    .iter()
                    .filter(|&&(other, _)| other == key)
                    .map(|&(_, at)| at),
            )
            .map(|at| self.other_records[at])
            .find(|other| &self.other_forms[other.start..other.end] == form)
            .map(|other| other.record)
    }

    /// Whether the record `first`, the first of an own key, holds the handle whose form is
    /// `form`: one of its entries in `first_records` is that form.
    fn first_holds(&self, first: usize, form: &[u8]) -> bool {
        self.first_holds_like(first, |held| held == form)
    }

    /// Whether the record `first`, the first of an own key, holds a handle in `first_records` whose
    /// form `is_like` tells.
    pub(crate) fn first_holds_like(&self, first: usize, is_like: impl Fn(&[u8]) -> bool) -> bool {
        let Ok(first) = u32::try_from(first) else {
            return false;
        };
        let at = self.first_records.partition_point(|&record| record < first);
        if self.first_records.get(at) != Some(&first) {
            return false;
        }
        let mut place = self.place_of(at);
        for &record in &self.first_records[at..] {
            if record != first {
                break;
            }
            let (held, next) = self.first_forms.read(place);
            if is_like(held) {
                return true;
            }
            place = next;
        }
        false
    }

    /// Where the form of the entry `at` of `first_records` begins in `first_forms`: at the mark
    /// before it, then past the forms between.
    fn place_of(&self, at: usize) -> FormPlace {
        let mut place = self.marks[at / FORM_MARK];
        for _ in 0..at % FORM_MARK {
            place = self.first_forms.read(place).1;
        }
        place
    }

    /// The first record that holds an id itself whose handle is `handle` ([`query_handle_into`]
    /// of the id) and whose own key the record `first` holds first ([`QueryIndex::first_holder`]):
    /// `first` where the own key is the id's handle (`None`) or `first` holds the handle, else
    /// the first record added with the handle, if any; of these records and the scope's before
    /// them (`before`).
    pub(crate) fn first_holder(
        &self,
        before: HandlesBefore<'_>,
        handle: Option<&[u8]>,
        first: usize,
    ) -> Option<usize> {
        let Some(form) = handle else {
            return Some(first);
        };
        if before
            .of(self, first)
            .is_some_and(|store| store.first_holds(first, form))
        {
            return Some(first);
        }
        before.other_before(form).or_else(|| self.other(form))
    }

    /// The record that is first with the handle of `id`, where an earlier record holds the own key
    /// of `id` by another handle (the table of other handles): `None` where the first record of
    /// the own key holds the handle itself, where no record does, and for an id whose own key is
    /// its handle. What a scope is still asked once its reader has ended ([`Self::end_reading`]).
    pub(crate) fn first_past_another_handle(&self, id: &ParsedSeqId) -> Option<usize> {
        if self.others.is_empty() {
            return None;
        }
        let mut form = Vec::new();
        query_handle_into(id, &mut form)
            .then(|| self.other(&form))
            .flatten()
    }

    /// The records of the table of other handles whose handle has a form that `is_like` tells.
    pub(crate) fn others_like<'s>(
        &'s self,
        is_like: impl Fn(&[u8]) -> bool + 's,
    ) -> impl Iterator<Item = usize> + 's {
        let forms = &self.other_forms;
        (self.other_records.iter())
            .filter(move |other| is_like(&forms[other.start..other.end]))
            .map(|other| other.record)
    }

    /// The records of the table of other handles, in order, one of several such handles more than
    /// once.
    pub(crate) fn past_another_records(&self) -> impl Iterator<Item = usize> + '_ {
        self.other_records.iter().map(|other| other.record)
    }

    /// How many handles the table of other handles holds: 0 where every record holds the own keys
    /// of its ids by the handle of the first record that holds them.
    pub(crate) fn past_another_handle(&self) -> usize {
        self.other_records.len()
    }

    /// Notes the id `id` of the record `item` in the table of other handles, where the record of
    /// the ids `first`, the first with the own key of `id`, does not hold its handle, nor any
    /// record noted before: what [`Self::add`] leaves in the table for a reader that has every
    /// record at hand and keeps no list of the first ones.
    pub(crate) fn note_past_another_handle(
        &mut self,
        item: usize,
        id: &ParsedSeqId,
        first: &[ParsedSeqId],
    ) {
        let mut form = Vec::new();
        if !query_handle_into(id, &mut form) {
            return;
        }
        let mut held = Vec::new();
        let first_holds = first.iter().any(|id| {
            held.clear();
            query_handle_into(id, &mut held) && held == form
        });
        if !first_holds && self.other(&form).is_none() {
            self.push_other(item, &form);
        }
    }

    /// Every handle kept, with its first record: those first with their own key, then the others.
    pub(crate) fn each(&self) -> impl Iterator<Item = (usize, &[u8])> {
        let mut place = self.marks.first().copied();
        let of_first = self.first_records.iter().map(move |&record| {
            let (form, next) = (self.first_forms).read(place.expect("an entry has its place"));
            place = Some(next);
            (record as usize, form)
        });
        of_first.chain(
            self.other_records
                .iter()
                .map(|other| (other.record, &self.other_forms[other.start..other.end])),
        )
    }

    /// Drops the list of the first records' handles, which only a reader that adds records asks;
    /// the table of other handles stays ([`Self::first_past_another_handle`]), empty in a scope
    /// whose records share no own key.
    pub(crate) fn end_reading(&mut self) {
        self.first_records = Vec::new();
        self.first_forms = FormBlocks::default();
        self.marks = Vec::new();
    }

    /// Adds the handles of `part`, a store of the records after these
    /// (`query_batch::QueryScope::absorb`): its forms in one run ([`FormBlocks::append`]).
    pub(crate) fn absorb(&mut self, part: QueryHandles) {
        debug_assert!(
            self.first_records.last() <= part.first_records.first()
                || part.first_records.is_empty(),
            "the part's records come after these"
        );
        debug_assert!(
            std::ptr::fn_addr_eq(self.key_of, part.key_of),
            "one key of a form"
        );
        let entries = self.first_records.len();
        self.first_records.extend_from_slice(&part.first_records);
        if let Some(mut place) = self.first_forms.append(&part.first_forms) {
            for at in entries..self.first_records.len() {
                if at.is_multiple_of(FORM_MARK) {
                    self.marks.push(place);
                }
                place = self.first_forms.read(place).1;
            }
        }
        for other in &part.other_records {
            let form = &part.other_forms[other.start..other.end];
            if self.other(form).is_none() {
                self.push_other(other.record, form);
            }
        }
    }
}

/// The number `N` of a local Seq-id `Query_N` as NCBI's scope finds a generated id: a local string
/// id in any case (`defline_set::scope_keys`), `N` decimal without a leading zero.
pub(crate) fn generated_number(id: &ParsedSeqId) -> Option<usize> {
    let ParsedSeqId::Local(ObjectId::Str(text)) = id else {
        return None;
    };
    generated_text_number(text)
}

/// The letters, in any case, before the number `N` of a generated id `Query_N`
/// ([`generated_number`]).
pub(crate) const GENERATED_ID_PREFIX: &[u8] = b"query_";

/// [`generated_number`] of the local string id with the letters `text`.
pub(crate) fn generated_text_number(text: &[u8]) -> Option<usize> {
    let digits = text
        .get(..GENERATED_ID_PREFIX.len())
        .filter(|prefix| prefix.eq_ignore_ascii_case(GENERATED_ID_PREFIX))
        .map(|_| &text[GENERATED_ID_PREFIX.len()..])?;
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
